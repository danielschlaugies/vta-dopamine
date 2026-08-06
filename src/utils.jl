module Utils

import StatsBase

export firing_rate_population, average_spike_frequency, spike_times, cv_isi, spikes_within_bursts
export da_spike_condition, release_dopamine!

using ..Equations

"""
    firing_rate_population(spike_times::Array{Float64}, bin_width::Float64, population_size::Int64=1)

Calculate the average population spike frequency

### Input

- `spike_times`     -- array holding timestamps of spike events, time in seconds
- `bin_width`       -- time window width in ms
- `population_size` -- number of neurons in the population

### Output

An array 'hist' holding the population average spike frequency for each time bin and an array 'bin_edges' holding the edges of the time bins.
The arrays satisfy length(bin_edges) = length(hist) + 1.
"""
function firing_rate_population(spike_times::Array{Float64}, bin_width::Float64, population_size::Int64=1)
    t_max = maximum(spike_times) 

    bin_width_s = bin_width / 1000

    N = Int64(cld(t_max, bin_width_s))
    hist = zeros(Int64, N) 

    for t in spike_times
        hist[Int64(cld(t, bin_width_s))] += 1
    end

    edges = (0:N) .* bin_width_s

    return hist ./ bin_width_s ./ population_size, edges
end

"""
    average_spike_frequency(time, voltage, threshold)

Calculates the average spiking frequency of time-voltage data given a spiking threshold

### Input

- `time`         -- time array
- `voltage`      -- voltage array
- `threshold`    -- threshold to detect spike  

### Output

A floating point number of the average number of spikes in the array per time unit
"""
function average_spike_frequency(time, voltage, threshold)
    upward_crossings = 0
    for i in 1:(length(voltage) - 1)
        if voltage[i] < threshold && voltage[i + 1] >= threshold
            upward_crossings += 1
        end
    end

    total_time = time[end] - time[1]
    #ERROR
    if total_time <= 0
        return -1.0
    end

    return upward_crossings / total_time
end

"""
    spike_times(time, voltage, threshold)

Calculates the spike times for upward threshold crossing spiking threshold

### Input

- `time`         -- time array
- `voltage`      -- voltage array
- `threshold`    -- threshold to detect spike  

### Output

An array consisting of the times where a spike occurred.
"""
function spike_times(time::AbstractVector{Float64}, voltage::AbstractVector{Float64}, threshold::Float64)
    times = Float64[]
    for i in eachindex(voltage)[2:end]
        if voltage[i - 1] < threshold && voltage[i] >= threshold
            push!(times, time[i])
        end
    end

    return times
end

"""
    cv_isi(spikes::AbstractVector{Float64})

Calculates the coefficient of variation of inter-spike-intervals

### Input 

- `spikes`  -- array holding the spiking times

### Output

Coefficient of variation for inter-spike-intervals.
"""
function cv_isi(spikes::AbstractVector{Float64})
    isi = diff(spikes)
    return StatsBase.std(isi) / StatsBase.mean(isi)
end

"""
    percent_spikes_within_bursts(spikes::AbstractVector{Float64})

Computes the ratio of spikes that occur within bursts (SWB).
'Bursts are
identified as discrete events consisting of a sequence of spikes with
the burst onset defined by two consecutive spikes within an interval
less than 80 msec, and the burst termination defined by an interspike
interval greater than 160 msec'

### Input

- `spikes`  -- (sorted) spiking times in ms

### Output

SWB
"""
function spikes_within_bursts(spikes::AbstractVector{Float64})::Float64
    n = length(spikes) 

    spikes_in_bursts = 0
    in_burst = false

    @inbounds for i in 2:n
        isi = spikes[i] - spikes[i - 1]
        if in_burst
            if isi > 160.0
                in_burst = false
            else
                spikes_in_bursts += 1
            end
        elseif isi < 80.0
            in_burst = true
            spikes_in_bursts += 2
        end
    end

    return spikes_in_bursts / n
end

function da_spike_condition(out, u, t, integrator)
    v = @view u[4:(4 + integrator.p.N_DA - 1)]
    @inbounds for i in 1:integrator.p.N_DA
        # this threshold for DA spiking is mentioned in Morozova 2016
        out[i] = (v[i] - (-40.0))
    end
end

function release_dopamine!(integrator, idx)
    dopamine = @view integrator.u[(4 + integrator.p.N_DA * 4) : (4 + integrator.p.N_DA * 5 - 1)]
    for i in eachindex(idx)
        if idx[i] == 1
            dopamine[i] += Equations.DA.DA_max
        end
    end
end

end