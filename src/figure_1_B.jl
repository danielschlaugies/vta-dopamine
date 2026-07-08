include("glu_spikes.jl")
import Plots
import Random

Random.seed!(1234)

times_sync, indices_sync = glu_spikes(50, 100.0, 4.0, 0.28, 4.0, 5.0)
spikes_sync = Plots.scatter(
    times_sync, indices_sync,
    xlabel = "Time (s)",
    ylabel = "Glu unit",
    legend = false,
    xlim = (60, 70),
    ylim = (0, 50),
    grid = false,
    framestyle=:box,
    mc=:white,
    ms = 3,
    ma = 0.75
)


display(spikes_sync)