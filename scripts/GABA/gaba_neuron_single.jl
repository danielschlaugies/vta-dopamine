import OrdinaryDiffEq as DE
import Plots
using LaTeXStrings

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

function run_gaba(Tmax, g_lg)

    # initial conditions for v taken from Matlab implementation of Morozova 2016
    v_init = -40.0

    u0 = [v_init, Equations.GABA.n_inf(v_init), Equations.GABA.h_inf(v_init), 0]
    tspan = (0, Tmax)

    prob = DE.ODEProblem(GABAIntrinsic.gaba_intrinsic!, u0, tspan, g_lg)
    sol = DE.solve(prob)

    frequency = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], 0.0)

    return sol, frequency
end

function plot_leakage_rate()
    leak_conductances = collect(0.025:0.0025:0.075)
    gaba_rates = zeros(length(leak_conductances))

    for (i, g_lg) in enumerate(leak_conductances)
        _, freq = run_gaba(10_000.0, g_lg)
        gaba_rates[i] = freq
    end

    plt = Plots.scatter(
        leak_conductances,
        gaba_rates,
        legend=false,
        xlabel = latexstring("leak conductance ", L"(\mathrm{mS}\,\mathrm{cm}^{-2})"),
        ylabel = latexstring("firing rate ",  L"f ~(\mathrm{Hz})"),
        title = "Intrinsic GABA pacemaking, average over 10 s"
    )
    Plots.savefig(plt, joinpath(@__DIR__, "gaba_neuron_leak_conductance_frequency.svg"))
end

function plot_single_gaba()
    g_lg = 0.05
    sol, freq = run_gaba(1_000.0, g_lg)
    plt = Plots.plot(sol, idxs = [1], ylabel ="membrane potential (mV)", xlabel ="Time (ms)", title = latexstring("isolated GABA neuron without synaptic input\n ", L"g_{lg} = %$g_lg\, \mathrm{mS}\,\mathrm{cm}^{-2}"), label = false)
    Plots.savefig(plt, joinpath(@__DIR__, "gaba_neuron_single.svg"))
end

plot_leakage_rate()
plot_single_gaba()