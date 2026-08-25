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
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = reshape(collect(1:10), 10, 1)
const DA_thresh = -40.0
const GABA_thresh = 0.0

function run(nu_glu::Float64, N_s::Float64; jitter = true)
    Tmax = 20_000.0

    rng = Random.Xoshiro(1234)

    spikes, glu_indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, Tmax / 1000, 5.0; jitter = jitter, rng = rng, start_synchronous = true)
    spikes *= 1000.0 # convert to ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    j = Parameters.j_sigmoid.(cumulative_signal)

    p = Parameters.ModelParameters(
        1,  # N DA
        50, # N GABA
        [0.18], # g_l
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
    # 9:58 -> GABA voltages
    # 159:208 -> GABA activations
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = [1, 2, 3, 4, 8, 9:58..., 159:208...], callback = dopamine_callback)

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
        markerstrokewidth = 1.0,
        markerstrokecolor = ink,
        color = ink,
        alpha = 0.82,
        ylabel = "Glu index",
        title = "Glutamatergic input",
        ylim=(0.5, 50.5),
        yticks = 10:10:50,
        grid  = false,
        common...
    )

    # GABA spikes plot
    gaba_spike_indices = []
    gaba_spike_times = []
    for i in 1:10
        v_gaba = sol[6 + i - 1, :]
        spike_times = Utils.spike_times(sol.t, v_gaba, GABA_thresh)
        append!(gaba_spike_indices, fill(i, length(spike_times)))
        append!(gaba_spike_times, spike_times)
    end
    gaba_spike_plot = Plots.scatter(
        gaba_spike_times ./ 1000.0,
        gaba_spike_indices;
        markershape = :vline,
        markersize = 3.0,
        markerstrokewidth = 1.15,
        markerstrokecolor = gaba,
        color = gaba,
        alpha = 0.88,
        ylabel = "GABA neuron",
        title = "GABA population spikes",
        ylim=(0.5, 10.5),
        yticks = 2:2:10,
        grid  = false,
        common...
    )

    # GABA gating
    gaba_gating = sum(sol[56:65, :], dims=1)' ./ 10.0
    gaba_gating_plot = Plots.plot(
        trace_time_s,
        gaba_gating;
        color = gaba,
        alpha = 1.35,
        title = "GABA gating",
        ylim=(0, 1),
        yticks = 0.2:0.2:0.8,
        grid  = false,
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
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
        ylim=(0.04, 0.08),
        yticks = 0.04:0.01:0.08,
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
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
        ylim=(0, 0.025),
        yticks = 0:0.005:0.025,
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
        common...
    ) 

    # DA neuron voltage plot
    da_voltage = sol[4, :]
    da_voltage_plot = Plots.plot(
        trace_time_s,
        da_voltage;
        color = voltage,
        linewidth = 1.3,
        ylabel = "membrane potential (mV)",
        title = "DA neuron membrane potential",
        yticks = -60:30:30,
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
        common...
    )

    # dopamine concentration plot
    dopamine_concentration = sol[5, :]
    dopamine_concentration_plot = Plots.plot(
        trace_time_s,
        dopamine_concentration;
        color = dopamine,
        linewidth = 1.7,
        ylabel = latexstring("[DA] ",  L"(\mu \textrm{M})"),
        title = "Dopamine concentration",
        xlabel = "Time (s)",
        xgrid=false,
        ygrid = true,
        gridcolor = "#DCE2E7",
        gridalpha = 0.55,
        common...
    )    

    for p in (glu_spike_plot, gaba_spike_plot, gaba_gating_plot, nmda_activation_plot) 
        Plots.plot!(p; xformatter = _ -> "")
    end
    Plots.plot!(dopamine_concentration_plot; bottom_margin = 7Plots.mm)

    plt = Plots.plot(
        glu_spike_plot,
        gaba_spike_plot,
        gaba_gating_plot,
        nmda_activation_plot,
        Plots.plot(ampa_activation_plot; xformatter = _ -> ""),
        Plots.plot(da_voltage_plot; xformatter = _ -> ""),
        dopamine_concentration_plot;
        layout = Plots.grid(7, 1; heights = [0.15, 0.12, 0.145, 0.145, 0.145, 0.15, 0.145]),
        size = (1600, 900),
        dpi = 180,
        margin = 0Plots.mm
    )

    Plots.savefig(plt, joinpath(@__DIR__, "morozova_like_figure_2.png"))

    return plt, sol
end