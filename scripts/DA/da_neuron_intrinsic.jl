import OrdinaryDiffEq as DE
import Plots
using LaTeXStrings

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

# I_h and I_GIRK depend on ethanol concentration
const EtOh = 0.0

function da_intrinsic!(du, u, p, t)

    v, Ca, h, q = u

    m = Equations.DA.m_inf(v)

    g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v)
    g_KCa = Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca)
    g_K = Parameters.g_bar_K * Equations.DA.k_gating(v)
    g_sNa = Parameters.g_bar_sNa * Equations.DA.sNa_gating(v)
    g_Na = Parameters.g_bar_Na * m^3 * h
    g_l = p

    #dv/dt
    du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
        g_KCa * (Parameters.E_K - v) +                          # I_KCa
        g_K * (Parameters.E_K - v) +                            # I_K
        g_sNa * (Parameters.E_Na - v) +                         # I_sNa
        g_Na * (Parameters.E_Na - v) +                          # I_Na
        g_l * (Parameters.E_l - v) +                            # I_l
        Parameters.g_h(EtOh) * q * (Parameters.E_h - v) +       # I_h
        Parameters.g_GIRK(EtOh) * (Parameters.E_K - v)   # I_GIRK

    #dCa/dt
    du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, p, Parameters.E_Ca)

    du[3], du[4] = Equations.DA.gating_derivatives(v, h, q)
    

end

const PLOT_STYLE = (
    framestyle = :box,
    gridalpha = 0.2,
    linewidth = 1.5,
    guidefontsize = 11,
    tickfontsize = 9,
    titlefontsize = 12,
)

function plot_voltage_and_ca()
    # initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
    v_init = -60.0

    u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
    tspan = (0, 5000)

    g_l = 0.18
    prob = DE.ODEProblem(da_intrinsic!, u0, tspan, 0.18)
    sol = DE.solve(prob)

    time_s = sol.t / 1000.0
    voltage_plot = Plots.plot(time_s, sol[1, :]; PLOT_STYLE, ylabel = L"V\;(\mathrm{mV})",label = false)
    calcium_plot = Plots.plot(time_s, sol[2, :]; PLOT_STYLE, ylabel = L"[\mathrm{Ca}^{2+}]\;(\mathrm{nM})", xlabel = "Time (s)", label = false, color=:darkorange)

    figure = Plots.plot(
        voltage_plot,
        calcium_plot,
        layout = (2, 1),
        size = (750, 550),
        link = :x,
        plot_title = latexstring("Isolated DA neuron activity, ", L"g_l = %$g_l\, \mathrm{mS}\,\mathrm{cm}^{-2}"),
        left_margin = 5Plots.mm,
        bottom_margin = 4Plots.mm,
    )

    # plt = Plots.plot(sol, idxs = [1, 2], label = [L"V \; (mV)" L"Ca^{2+}\;(nM)"], xlabel="Time (ms)", plot_title="DA neuron with intrinsic currents")
    Plots.savefig(figure, joinpath(@__DIR__, "da_neuron_intrinsic_voltage_ca.svg"))
end

function plot_leakage_rate()

    leak_conductances = collect(0.13:0.005:0.23)
    da_rates = zeros(length(leak_conductances))
    Tmax = 100_000.0

    for (i, g_l) in enumerate(leak_conductances)
        v_init = -60.0
        u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
        tspan = (0, Tmax)

        prob = DE.ODEProblem(da_intrinsic!, u0, tspan, g_l)
        sol = DE.solve(prob)

        freq = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], -40.0)
        da_rates[i] = freq
    end

    p = Plots.scatter(leak_conductances, da_rates;
        PLOT_STYLE,
        xlabel = latexstring("Leak conductance ", L"g_l\;(\mathrm{mS}\,\mathrm{cm}^{-2})"),
        ylabel=latexstring("Firing rate ", L"f\;(\mathrm{Hz})"),
        ylim=(0, 4),
        marker =:circle,
        markersize=4,
        linewidth=1.5,
        label=false,
        size = (650, 450),
        plot_title="Intrinsic DA neuron pacemaking\naverage over $(Tmax / 1000) s",
        left_margin = 5Plots.mm,
        bottom_margin = 4Plots.mm,
    )
    Plots.savefig(p, joinpath(@__DIR__, "da_neuron_intrinsic_leak_conductance_voltage.svg"))
end

plot_voltage_and_ca()
plot_leakage_rate()