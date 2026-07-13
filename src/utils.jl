module Utils

export firing_rate_population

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



end