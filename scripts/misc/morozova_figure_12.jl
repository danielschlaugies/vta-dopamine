import Plots
import DifferentialEquations as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions

using LaTeXStrings
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

Random.seed!(1234)

g_l = rand(Distributions.Uniform(0.13, 0.23), 100)
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = hcat((Random.randperm(50)[1:10] for _ in 1:100)...)
const DA_thresh = -40.0

function run(nu_glu::Float64, N_s::Float64; jitter = true)
    Tmax = 20_000.0

    rng = Random.Xoshiro(1234)

    spikes, glu_indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, Tmax / 1000.0, 5.0; jitter, rng, start_synchronous = true)
    spikes *= 1000.0 # convert to ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    j = Parameters.j_sigmoid.(cumulative_signal)

    p = Parameters.ModelParameters(
        100,  # N DA
        50, # N GABA
        g_l,
        g_lg,
        connections,
        j,
        0.0,
        Parameters.g_h(0.0),
        Parameters.g_GIRK(0.0),
        Parameters.g_AMPA_DA(0.0),
        Parameters.g_GABA(0.0)
    )

    u0 = SmallNetwork.get_initial_conditions(p)
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    dopamine_callback = CB.VectorContinuousCallback(Utils.da_spike_condition, Utils.release_dopamine!, p.N_DA; interp_points = 0, save_positions = (false, false))
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = [1, 2, 3, (4:103)..., (404:503)...], callback = dopamine_callback)

    xlim = (10_000, 12_000)
    xlim_s = (10.0, 12.0)
    xticks_s = 10.0:0.5:12.0
    trace_time_s = sol.t ./ 1000.0
    spike_time_s = spikes ./ 1000.0

    ink = "#25364A"
    gaba = "#D55E00"
    nmda = "#009E73"
    ampa = "#0072B2"
    voltage = "#7A5195"
    dopamine = "#CC79A7"

    common = (
        xlim = xlim_s,
        xticks = xticks_s,
        legend = false,
        framestyle = :axes,
        tickfontsize = 9,
        guidefontsize = 10,
        titlefontsize = 11,
        titlelocation = :left,
        left_margin = 8Plots.mm,
        right_margin = 4Plots.mm,
        top_margin = 2Plots.mm,
        bottom_margin = 1Plots.mm,
    )


    # Glu spike plot
    glu_spike_plot = Plots.scatter(
        spike_time_s,
        glu_indices;
        markershape = :vline,
        markersize = 2.5,
        ylabel = "Glu index",
        title = "Glu neuron spikes",
        ylim = (0.5, 50.5),
        yticks = 10:10:50,
        xlim = xlim_s,
        grid = false,
        common...
    )

    # NMDA activation plot
    nmda_activation = sol[3, :]
    nmda_activation_plot = Plots.plot(
        trace_time_s,
        nmda_activation;
        color = nmda,
        linewidth = 1.5,
        ylabel = L"p_{NMDA}",
        title = "NMDA activation",
        ylim = (0.04, 0.08),
        yticks = 0.04:0.01:0.08,
        ygrid = true,
        xgrid = false,
        gridcolor = "#DCE2E7",
        gridalpha = 0.5,
        common...
    )

    # AMPA activation plot
    ampa_activation = sol[1, :] .* sol[2, :] 
    ampa_activation_plot = Plots.plot(
        trace_time_s,
        ampa_activation;
        color = ampa,
        linewidth = 1.3,
        ylabel = L"p_{AMPA}",
        title = "AMPA activation",
        ylim = (0.0, 0.025),
        yticks = 0.0:0.005:0.025,
        ygrid = true,
        xgrid = false,
        gridcolor = "#DCE2E7",
        gridalpha = 0.5,
        common...
    )

    # DA neuron spike plot
    da_indices = []
    da_spike_times = []
    for i in 1:100
        v_da = sol[4 + i - 1, :]
        spike_times = Utils.spike_times(sol.t, v_da, DA_thresh)
        append!(da_indices, fill(i, length(spike_times)))
        append!(da_spike_times, spike_times)
    end
    da_spike_plot = Plots.scatter(
        da_spike_times ./ 1000.0,
        da_indices;
        markershape = :vline,
        markersize = 2.5,
        markerstrokewidth = 1.15,
        markerstrokecolor = dopamine,
        color = :black,
        alpha = 0.88,
        ylabel = "DA neuron",
        title = "DA population spikes",
        ylim=(0.5, 100.5),
        yticks = 0:25:100,
        grid  = false,
        common...
    )

    # dopamine concentration plot
    dopamine_concentration = sum(sol[104:203, :], dims=1)' ./ 100.0
    dopamine_concentration_plot = Plots.plot(
        trace_time_s,
        dopamine_concentration;
        color =:black,
        alpha = 1.35,
        title = "Population average dopamine concentration",
        ylabel = latexstring("[DA] ", L"(\mu\textrm{M})"),
        ylim=(0, 0.05),
        yticks = 0:0.01:0.05,
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
        xlabel = "Time (s)", 
        common...
    )    

    for p in (
        glu_spike_plot,
        nmda_activation_plot,
        ampa_activation_plot,
        da_spike_plot,
    )
        Plots.plot!(p; xformatter = _ -> "")
    end
    Plots.plot!(dopamine_concentration_plot; bottom_margin = 7Plots.mm)

    plt = Plots.plot(
        glu_spike_plot,
        nmda_activation_plot,
        ampa_activation_plot,
        da_spike_plot,
        dopamine_concentration_plot;
        layout = (5, 1),
        size = (1600, 900)
    )

    Plots.savefig(plt, joinpath(@__DIR__, "morozova_like_figure_12.png"))

    return plt, sol
end