include("glu_spikes.jl")
import Plots

ENV["QT_QPA_PLATFORM"] = "xcb"

spikes, indices = Glu.glu_spikes(50, 100.0, 10.0, 0.20, 4.0, 5.0)


times = vcat(spikes, spikes .+ 0.001)
changes = vcat(ones(Int, length(spikes)), -ones(Int, length(spikes)))

permutation = sortperm(times)
times = times[permutation]
changes = changes[permutation]

signal = cumsum(changes)

signal_plot = Plots.plot(times, signal)
display(signal_plot)

j(x) = 1.0 / (1.0 + exp(-(x - 9.0) / 1.3))

# j_plot = Plots.plot(times, j.(signal), ylim=(0, 1))
# display(j_plot)

xx = LinRange(0.0, 20.0, 21)
j_plot_input = Plots.scatter(xx, j.(xx))
display(j_plot_input)
