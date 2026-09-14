module Glu

import Distributions
import Random

export glu_spikes, bin_spike_counts

"""
    function glu_spikes(Tmax::Float64, nu_glu::Float64, N_s::Float64, interval_mean_period::Float64, sync_window::Float64)
    
Generate input spike trains.

### Input

- `N`                    -- number of Glutamatergic neurons
- `Tmax`                 -- maximum time, in seconds
- `nu_glu`               -- firing rate, in Hz
- `N_s`                  -- fraction of neurons which emit spikes synchronously
- `interval_mean_period` -- mean duration of synchronous and asynchronous intervals, in seconds
- `sync_window`          -- length of time window in which synchronized spikes occur, in milliseconds
- `jitter`               -- whether to jitter the synchronous spikes, defaults to true
- `start_synchronous`    -- whether to start with a synchronous interval, defaults to false. If set to false, type of first interval is determined by fair coin flip.
- `rng`                  -- pseudorandom number generator, defaults to Random.default_rng()

### Output

Array holding the spike times and an array holding the indices of the neurons spiking
"""

# see https://www.math.uchicago.edu/~may/VIGRE/VIGRE2010/REUPapers/Mcquighan.pdf on how to sample Poisson point process
function glu_spikes(N::Int64, Tmax::Float64, nu_glu::Float64, N_s::Float64, interval_mean_period::Float64, sync_window::Float64; jitter = true, start_synchronous = false, rng::Random.AbstractRNG = Random.default_rng())

    N_sync = floor(Int64, N * N_s)
    N_async = N - N_sync

    timepoints = Float64[]
    indices = Int64[]


    # asynchronous share of neurons
    for n in (N_sync + 1):N
        spikes = poisson_point_process(Tmax, nu_glu; rng)
        append!(timepoints, spikes)
        append!(indices, fill(n, length(spikes))) 
    end

    # synchronous share of neurons
    if N_sync > 0

        t = 0.0
        is_sync = start_synchronous || (rand(rng, Distributions.Uniform()) > 0.5)

        while t < Tmax

            block_duration = rand(rng, Distributions.Exponential(interval_mean_period)) 
            t_start = t
            t_end = min(Tmax, t_start + block_duration)
            # println(t_end)

            if is_sync
                mastersample = poisson_point_process(t_end - t_start, nu_glu; rng) .+ t_start
                
                if jitter
                    jitters = rand(rng, Distributions.Uniform(-sync_window / 2000, sync_window / 2000), (length(mastersample), N_sync))
                    timepoints_sync = vec(mastersample .+ jitters)
                else
                    timepoints_sync = vec(mastersample .+ zeros(length(mastersample), N_sync))
                end

                append!(timepoints, timepoints_sync)

                indices_sync = repeat(1:N_sync, inner = length(mastersample))
                append!(indices, indices_sync)
            else
                for n in 1:N_sync
                    spikes = poisson_point_process(t_end - t_start, nu_glu; rng) .+ t_start
                    append!(timepoints, spikes)
                    append!(indices, fill(n, length(spikes)))
                end
            end

            is_sync = !is_sync
            t = t_end
        end

    end

    return timepoints, indices 
end

"""
    poisson_point_process(Tmax::Float64, rate::Float64)

Sample from a Poisson process up to Tmax with a defined rate

### Input

- `Tmax` -- maximum time in seconds 
- `rate` -- rate in Hz 
- `rng`  -- pseudorandom number generator

### Output

Array holding the sampled times
"""
function poisson_point_process(Tmax::Float64, rate::Float64; rng::Random.AbstractRNG = Random.default_rng())

    # note that in Distributions.jl the exponential distribution is parametrised by a scale parameter, not by rate
    exponential_dist = Distributions.Exponential(1 / rate)

    T = Float64[]
    T_i = 0.0
    while T_i < Tmax
        T_i += rand(rng, exponential_dist)
        if T_i < Tmax
            push!(T, T_i)
        else
            break
        end
    end

    return T
end

"""
    bin_spike_counts(spikes_ms, tmax_ms; bin_width_ms = 1.0)

Count spikes within bins.

### Input 

- `spikes_ms`   -- array holding the spiking times (in ms)
- `tmax_ms`     -- maximum time (in ms)
- `bin_width_ms`-- bin width in ms, defaults to 1 ms

### Output

Return an array of counts per bin, i.e. output[i] = #{ t in spikes_ms | t in [(i - 1) * bin_width, i * bin_width) } 
"""
function bin_spike_counts(spikes_ms::Vector{Float64}, tmax_ms::Float64; bin_width_ms::Float64 = 1.0)
    nbins = ceil(Int64, tmax_ms / bin_width_ms) 
    counts = zeros(Float64, nbins)

    @inbounds for t in spikes_ms
        if 0.0 <= t <= tmax_ms
            bin = clamp(round(Int, t / bin_width_ms) + 1, firstindex(counts), lastindex(counts))
            # bin = floor(Int, t / bin_width_ms) + 1
            counts[bin] += 1.0
        end
    end

    return counts
end

end
