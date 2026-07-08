import Distributions

#TODO set seed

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

### Output

Array holding the spike times and an array holding the indices of the neurons spiking
"""

#TODO this needs to be redone
# see https://www.math.uchicago.edu/~may/VIGRE/VIGRE2010/REUPapers/Mcquighan.pdf on how to sample Poisson point process
function glu_spikes(N::Int64, Tmax::Float64, nu_glu::Float64, N_s::Float64, interval_mean_period::Float64, sync_window::Float64)

    N_sync = floor(Int64, N * N_s)
    N_async = N - N_sync

    timepoints = []
    indices = []

    # asynchronous share of neurons
    n_sampling_points_async = rand(Distributions.Poisson(Tmax * nu_glu), N_async)

    # generate async spiking time points
    timepoints_async = rand(Distributions.Uniform(0, Tmax), sum(n_sampling_points_async))
    append!(timepoints, timepoints_async) 

    # assign corresponding indices
    indices_async = Vector{Int64}(undef, sum(n_sampling_points_async))
    k = 1
    for (i, n_points) in enumerate(n_sampling_points_async)
        indices_async[k:k + n_points - 1] .= i + N_sync
        k += n_points
    end
    append!(indices, indices_async)

    # synchronous share of neurons
    if N_sync > 0

        n_windows = rand(Distributions.Poisson(Tmax / interval_mean_period))
        t_windows = rand(Distributions.Uniform(0, Tmax), n_windows)

        # add starting point
        if !(0.0 in t_windows)
            push!(t_windows, 0.0)
        end
        # add endpoint
        if !(Tmax in t_windows)
            push!(t_windows, Tmax)
        end

        sort!(t_windows)   

        SYNC = rand(Distributions.Uniform()) > 0.5

        for (t_start, t_end) in zip(@view(t_windows[1:end-1]), @view(t_windows[2:end]))

            if SYNC
                n_sampling_points_sync = rand(Distributions.Poisson((t_end - t_start) * nu_glu))
                mastersample = rand(Distributions.Uniform(t_start, t_end), n_sampling_points_sync)
                
                jitters = rand(Distributions.Uniform(0, sync_window / 1000), (n_sampling_points_sync, N_sync))

                timepoints_sync = vec(mastersample .+ jitters)
                indices_sync = repeat(1:N_sync, inner = n_sampling_points_sync)
            else
                n_sampling_points_sync = rand(Distributions.Poisson((t_end - t_start) * nu_glu), N_sync)

                timepoints_sync = rand(Distributions.Uniform(t_start, t_end), sum(n_sampling_points_sync))

                indices_sync = Vector{Int64}(undef, sum(n_sampling_points_sync))
                k = 1
                for (i, n_points) in enumerate(n_sampling_points_sync)
                    indices_sync[k:k + n_points - 1] .= i
                    k += n_points
                end
            end

            SYNC = !SYNC
            append!(timepoints, timepoints_sync)
            append!(indices, indices_sync)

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

### Output

Array holding the sampled times
"""
function poisson_point_process(Tmax::Float64, rate::Float64)

    exponential_dist = Distributions.Exponential(1 / rate)

    T = []
    T_i = 0.0
    while T_i < Tmax
        append!(T, T_i)
        T_i = T[end] + rand(exponential_dist)
    end

    return T
end