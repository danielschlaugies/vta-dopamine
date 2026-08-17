using VTADopamine

import Plots
import Random

ENV["QT_QPA_PLATFORM"] = "xcb"

Random.seed!(1234)

N::Int64 = 50
Tmax::Float64 = 100.0
nu_glu::Float64 = 4.0
interval_mean::Float64 = 4.0
window_length::Float64 = 5.0
bin_width::Float64 = 50.0

times_sync, indices_sync = Glu.glu_spikes(N, Tmax, nu_glu, 0.28, interval_mean, window_length)
rate_sync, bins_sync = Utils.firing_rate_population(times_sync, bin_width, length(unique(indices_sync)))

glu_plots_style = (
    legend = false,
    xlim = (60, 70),
    ylim = (0, 50),
    grid = false,
    framestyle=:box,
    mc=:white,
    ms = 1.5,
    ma = 0.75,
    # size = (800, 400)
)

rate_plots_style = (
    # xlabel = "Time (s)",
    # ylabel = "Glu firing rate (Hz)",
    ylim = (0, 25),
    xlim = (0, 100),
    legend = false,
    grid = false,
)

plot_spikes_sync = Plots.scatter(
    times_sync, indices_sync;
    glu_plots_style...,
    title = "High synchrony",
)
plot_rate_sync = Plots.plot(
    bins_sync[2:end], rate_sync;
    rate_plots_style...,
    xlabel = "Time (s)"
)


times_async, indices_async = Glu.glu_spikes(N, Tmax, nu_glu, 0.0, interval_mean, window_length)

rate_async, bins_async = Utils.firing_rate_population(times_async, bin_width, length(unique(indices_sync)))

plot_spikes_async = Plots.scatter(
    times_async, indices_async;
    glu_plots_style...,
    title = "Low synchrony",
    ylabel = "Glu unit",
)
plot_rate_async = Plots.plot(
    bins_async[2:end], rate_async;
    rate_plots_style...,
    xlabel = "Time (s)",
    ylabel = "Glu firing rate (Hz)",
)

p = Plots.plot(plot_spikes_async, plot_spikes_sync, plot_rate_async,plot_rate_sync)
Plots.savefig(p, joinpath(@__DIR__, "figure_1_B.svg"))
display(p)