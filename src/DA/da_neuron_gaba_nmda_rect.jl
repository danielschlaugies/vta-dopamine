import OrdinaryDiffEq as DE
import Plots

include(joinpath(@__DIR__, "..", "parameters.jl"))
include(joinpath(@__DIR__, "..", "equations.jl"))


ENV["QT_QPA_PLATFORM"] = "xcb"

const EtOH = 0.0

function da_common!(du, u, p, t)
        v, Ca, m, h, q = u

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

        du[3], du[4], du[5] = Equations.DA.gating_derivatives(v, m, h, q)
        
end

function morozova_2016_figure_A1()
    # the actual conductances used here are heuristics for now
    # const gNMDA = Parameters.g_bar_NMDA_DA * 0.03 
    gNMDA = 20.0 

    NMDA_end = 4000.0
    NMDA_start = 6000.0

    # const gGABA = Parameters.g_GABA(EtOH) * 0.2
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

    u0 = [v_init, 40.0, Equations.DA.m_inf(v_init), Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
    Tmax = 8000.0
    tspan = (0, Tmax)

    prob = DE.ODEProblem(da!, u0, tspan, ())
    sol = DE.solve(prob)
    # @btime DE.solve(prob);


    # Plot conductances first
    plot_conductances = Plots.plot(
        ylabel = "Conductance (mS/cm^2)",
        xlabel = "",
        ylim = (0, 20),
        xticks = false,
        legend = :right
    )

    Plots.plot!(plot_conductances, [0, NMDA_end, NaN, NMDA_start, Tmax], [gNMDA, gNMDA, NaN, gNMDA, gNMDA], label ="g bar NMDA")
    Plots.plot!(plot_conductances, [0, GABA_end, NaN, GABA_start, Tmax], [gGABA, gGABA, NaN, gGABA, gGABA], label ="g GABA")



    plt = Plots.plot(sol, idxs = [1], ylabel = "v [mV]", xlabel="Time [ms]", legend = false)

    figure =  Plots.plot(
        plot_conductances,
        plt,
        
        layout = Plots.grid(2, 1, heights = [0.25, 0.75]),
        link = :x
    )

    Plots.savefig(figure, joinpath(@__DIR__, "DA_tonic_NMDA_GABA_1.svg"))
    return figure
end

function morozova_2016_figure_A2()
    # the actual conductances used here are heuristics for now
    # const gNMDA = Parameters.g_bar_NMDA_DA * 0.03 
    gNMDA = 20.0 

    NMDA_start = 3000.0
    NMDA_end = 5000.0

    # const gGABA = Parameters.g_GABA(EtOH) * 0.2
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

    u0 = [v_init, 40.0, Equations.DA.m_inf(v_init), Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
    Tmax = 8000.0
    tspan = (0, Tmax)

    prob = DE.ODEProblem(da!, u0, tspan, ())
    sol = DE.solve(prob)
    # @btime DE.solve(prob);


    # Plot conductances first
    plot_conductances = Plots.plot(
        ylabel = "Conductance (mS/cm^2)",
        xlabel = "",
        # ylim = (0, 20),
        xticks = false,
        legend = :right
    )

    Plots.plot!(plot_conductances, [NMDA_start, NMDA_end], [gNMDA, gNMDA], label ="g bar NMDA")
    Plots.plot!(plot_conductances, [GABA_start, GABA_end], [gGABA, gGABA], label ="g GABA")



    plt = Plots.plot(sol, idxs = [1], ylabel = "v [mV]", xlabel="Time [ms]", legend = false)

    figure =  Plots.plot(
        plot_conductances,
        plt,
        
        layout = Plots.grid(2, 1, heights = [0.25, 0.75]),
        link = :x
    )

    Plots.savefig(figure, joinpath(@__DIR__, "DA_tonic_NMDA_GABA_2.svg"))
    return figure
end