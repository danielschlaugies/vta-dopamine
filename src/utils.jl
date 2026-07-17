module Utils

export firing_rate_population, average_spike_frequency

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

end