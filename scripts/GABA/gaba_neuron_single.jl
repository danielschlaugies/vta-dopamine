import OrdinaryDiffEq as DE
import Plots

using VTADopamine


ENV["QT_QPA_PLATFORM"] = "xcb"

function gaba!(du, u, p, t)

    v, n, h, GABA = u

    m = Equations.GABA.m_inf(v)

    g_lg = p

    #dv/dt
    du[1] = Parameters.g_bar_Nag * m^3 * h * (Parameters.E_Na - v) +    # I_Na
        Parameters.g_bar_Kg * n^4 * (Parameters.E_K - v) +              # I_K
        g_lg * (Parameters.E_lg - v)                                    # I_leak

    #dn/dt and dh/dt
    du[2], du[3] = Equations.GABA.gating_derivatives(v, n, h)

    #dGABA/dt
    du[4] = Parameters.GABA_gating_differential(v, GABA)
end

function run_gaba(Tmax, g_lg)

    # initial conditions for v taken from Matlab implementation of Morozova 2016
    v_init = -40.0

    u0 = [v_init, Equations.GABA.n_inf(v_init), Equations.GABA.h_inf(v_init), 0]
    tspan = (0, Tmax)

    prob = DE.ODEProblem(gaba!, u0, tspan, g_lg)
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
        xlabel = "leak conductance (mS/cm^2)",
        ylabel = "frequency (Hz)"
    )
    Plots.savefig(plt, joinpath(@__DIR__, "gaba_neuron_leak_conductance_frequency.svg"))
end

function plot_single_gaba()
    sol, freq = run_gaba(1_000.0, 0.05)
    plt = Plots.plot(sol, idxs = [1], label ="V [mV]", xlabel ="Time [ms]", title ="single GABA neuron without external currents")
    Plots.savefig(plt, joinpath(@__DIR__, "gaba_neuron_single.svg"))
end

plot_leakage_rate()
plot_single_gaba()