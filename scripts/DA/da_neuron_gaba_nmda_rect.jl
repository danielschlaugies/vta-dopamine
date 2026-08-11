ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

import OrdinaryDiffEq as DE
import Plots
using LaTeXStrings

using VTADopamine

const EtOH = 0.0

const NMDA_COLOR = "#0072B2"
const GABA_COLOR = "#D55E00"
const PLOT_STYLE = (
    framestyle = :box,
    grid = :y,
    gridalpha = 0.18,
    linewidth = 1.5,
    guidefontsize = 11,
    tickfontsize = 9,
    titlefontsize = 12,
)

function da_common!(du, u, p, t)
        v, Ca, h, q = u

        m = Equations.DA.m_inf(v)

        g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v)
        g_KCa = Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca)
        g_K = Parameters.g_bar_K * Equations.DA.k_gating(v)
        g_sNa = Parameters.g_bar_sNa * Equations.DA.sNa_gating(v)
        g_Na = Parameters.g_bar_Na * m^3 * h
        g_l = 0.18

        #dv/dt
        du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
            g_KCa * (Parameters.E_K - v) +                          # I_KCa
            g_K * (Parameters.E_K - v) +                            # I_K
            g_sNa * (Parameters.E_Na - v) +                         # I_sNa
            g_Na * (Parameters.E_Na - v) +                          # I_Na
            g_l * (Parameters.E_l - v) +                            # I_l
            Parameters.g_h(EtOH) * q * (Parameters.E_h - v) +       # I_h
            Parameters.g_GIRK(EtOH) * (Parameters.E_K - v)   # I_GIRK

        #dCa/dt
        du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, g_l, Parameters.E_Ca)

        du[3], du[4] = Equations.DA.gating_derivatives(v, h, q)
        
end

"""Return a step trace for a conductance active during `intervals` (all times in ms)."""
function conductance_protocol(intervals, conductance, tmax)
    times = Float64[0.0]
    values = Float64[0.0]

    for (start_time, end_time) in intervals
        if times[end] < start_time
            push!(times, start_time)
            push!(values, 0.0)
        end
        append!(times, (start_time, end_time, end_time))
        append!(values, (conductance, conductance, 0.0))
    end

    if times[end] < tmax
        push!(times, tmax)
        push!(values, 0.0)
    end

    return times ./ 1000.0, values
end

function plot_conductance_protocol(time, values, conductance, color, ylabel, time_limits)
    protocol_plot = Plots.plot(
        time,
        values;
        PLOT_STYLE...,
        color,
        label = false,
        xlim = time_limits,
        ylim = (-0.08 * conductance, 1.12 * conductance),
        yticks = [0.0, conductance],
        xticks = false,
        fillrange = 0.0,
        fillalpha = 0.12,
    )
    Plots.annotate!(
        protocol_plot,
        time_limits[1] + 0.02 * (time_limits[2] - time_limits[1]),
        0.78 * conductance,
        Plots.text(ylabel, 9, :left),
    )
    return protocol_plot
end

function plot_protocol_response(
    sol,
    nmda_intervals,
    gNMDA,
    gaba_intervals,
    gGABA,
    tmax;
    title,
    filename,
)
    nmda_time, nmda_conductance = conductance_protocol(nmda_intervals, gNMDA, tmax)
    gaba_time, gaba_conductance = conductance_protocol(gaba_intervals, gGABA, tmax)
    time_limits = (0.0, tmax / 1000.0)

    nmda_plot = plot_conductance_protocol(
        nmda_time,
        nmda_conductance,
        gNMDA,
        NMDA_COLOR,
        L"g_{\mathrm{NMDA}}\;(\mathrm{mS/cm^2})",
        time_limits,
    )
    gaba_plot = plot_conductance_protocol(
        gaba_time,
        gaba_conductance,
        gGABA,
        GABA_COLOR,
        L"g_{\mathrm{GABA}}\;(\mathrm{mS/cm^2})",
        time_limits,
    )

    voltage_plot = Plots.plot(
        sol.t ./ 1000.0,
        sol[1, :];
        PLOT_STYLE...,
        color = :black,
        linewidth = 1.0,
        label = false,
        ylabel = L"V\;(\mathrm{mV})",
        xlabel = "Time (s)",
        xlim = time_limits,
    )

    figure = Plots.plot(
        nmda_plot,
        gaba_plot,
        voltage_plot;
        layout = Plots.grid(3, 1, heights = [0.17, 0.17, 0.66]),
        link = :x,
        size = (900, 620),
        plot_title = title,
        left_margin = 6Plots.mm,
        right_margin = 3Plots.mm,
        bottom_margin = 4Plots.mm,
        top_margin = 2Plots.mm,
    )

    Plots.savefig(figure, joinpath(@__DIR__, filename))
    return figure
end

function morozova_2016_figure_A1()
    gNMDA = 20.0 

    NMDA_end = 4000.0
    NMDA_start = 6000.0

    gGABA = 5.9

    GABA_end = 1500.0
    GABA_start = 3000.0

    function da!(du, u, p, t)

        da_common!(du, u, p, t)

        v = u[1]

        # I_NMDA
        if t <= NMDA_end || t >= NMDA_start
            du[1] += gNMDA * Equations.Synapses.nmda_gating(v) * (Parameters.E_NMDA - v)
        end
        # I_GABA
        if t <= GABA_end || t >= GABA_start
            du[1] += gGABA * (Parameters.E_GABA - v)
        end
    end


    # initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
    v_init = -60.0

    u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
    Tmax = 8000.0
    tspan = (0, Tmax)

    prob = DE.ODEProblem(da!, u0, tspan, ())
    sol = DE.solve(prob; tstops = [GABA_end, GABA_start, NMDA_end, NMDA_start])

    return plot_protocol_response(
        sol,
        [(0.0, NMDA_end), (NMDA_start, Tmax)],
        gNMDA,
        [(0.0, GABA_end), (GABA_start, Tmax)],
        gGABA,
        Tmax;
        title = "DA neuron response to conductance withdrawal",
        filename = "DA_tonic_NMDA_GABA_1.svg",
    )
end

function morozova_2016_figure_A2()
    gNMDA = 20.0 

    NMDA_start = 3000.0
    NMDA_end = 5000.0

    gGABA = 2.0

    GABA_start = 1500.0
    GABA_end = 6500.0

    function da!(du, u, p, t)

        da_common!(du, u, p, t)

        v = u[1]

        # I_NMDA
        if NMDA_start <= t <= NMDA_end
            du[1] += gNMDA * Equations.Synapses.nmda_gating(v) * (Parameters.E_NMDA - v)
        end
        # I_GABA
        if GABA_start <= t <= GABA_end
            du[1] += gGABA * (Parameters.E_GABA - v)
        end
    end


    # initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
    v_init = -60.0

    u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
    Tmax = 8000.0
    tspan = (0, Tmax)

    prob = DE.ODEProblem(da!, u0, tspan, ())
    sol = DE.solve(prob; tstops = [GABA_start, NMDA_start, NMDA_end, GABA_end])

    return plot_protocol_response(
        sol,
        [(NMDA_start, NMDA_end)],
        gNMDA,
        [(GABA_start, GABA_end)],
        gGABA,
        Tmax;
        title = "DA neuron response to conductance application",
        filename = "DA_tonic_NMDA_GABA_2.svg",
    )
end

function main()
    figure_A1 = morozova_2016_figure_A1()
    figure_A2 = morozova_2016_figure_A2()
    return figure_A1, figure_A2
end