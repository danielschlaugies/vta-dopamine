
import DifferentialEquations as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions


using VTADopamine


ENV["QT_QPA_PLATFORM"] = "xcb"

Random.seed!(1234)
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = reshape(collect(1:10), 10, 1)
const DA_thresh = -40.0

function run(jitter::Bool)
    Tmax = 20_000.0

    spikes, _ = Glu.glu_spikes(50, Tmax / 1000, 14.0, 0.14, 4.0, 5.0; jitter = jitter)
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
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = [1, 2, 3, 4, 158:167...])

    s_act_AMPA = sol[1, :]
    s_des_AMPA = sol[2, :]
    p_AMPA = s_act_AMPA .* s_des_AMPA

    s_act_NMDA = sol[3, :]
    p_NMDA = s_act_NMDA

    v = sol[4, :]

    GABA = sum(sol[5:14, :], dims = 1)' / 10.0

    I_AMPA = Parameters.g_AMPA_DA(p.EtOH) .* p_AMPA .* (Parameters.E_AMPA .- v)
    I_NMDA = Parameters.g_bar_NMDA_DA .* Equations.Synapses.nmda_gating.(v) .* p_NMDA .* (Parameters.E_NMDA .- v)
    I_GABA = Parameters.g_GABA(p.EtOH) .* GABA .* (Parameters.E_GABA .- v)

    xlim = (10_000, 11_000)

    plot_v = Plots.plot(sol.t, v, xlim = xlim, label="v")

    plot_AMPA = Plots.plot(sol.t, I_AMPA, xlim = xlim, label="I_AMPA")
    plot_NMDA = Plots.plot(sol.t, I_NMDA, xlim = xlim, label="I_NMDA")
    plot_GABA = Plots.plot(sol.t, I_GABA, xlim = xlim, label="I_GABA")


    plot_p_AMPA = Plots.plot(sol.t, p_AMPA, xlim = xlim, label="p_AMPA")
    plot_p_NMDA = Plots.plot(sol.t, p_NMDA, xlim = xlim, label="p_NMDA")
    plot_p_GABA = Plots.plot(sol.t, GABA, xlim = xlim, label="GABA")

    plt = Plots.plot(plot_v, plot_v, plot_AMPA, plot_p_AMPA, plot_NMDA,  plot_p_NMDA, plot_GABA, plot_p_GABA; layout = (4, 2), size = (1800, 900), xlabel = "Time (ms)")


    Plots.savefig(plt, joinpath(@__DIR__, "synaptic_currents.png"))

    return sol, I_AMPA, I_NMDA, I_GABA, plt
end