import Plots
import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK


using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

function da_neuron!(du, u, p, t)
    v, Ca, h, q = u

    m = Equations.DA.m_inf(v)

    g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v)
    g_KCa = Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca)
    g_K = Parameters.g_bar_K * Equations.DA.k_gating(v)
    g_sNa = Parameters.g_bar_sNa * Equations.DA.sNa_gating(v)
    g_Na = Parameters.g_bar_Na * m^3 * h

    g_l = 0.18
    

    EtOh = 0.0
    if (20_000.0 <= t <= 30_000.0) || (40_000.0 <= t <= 50_000.0)
        EtOh = 1.5
    end


    # dv/dt
    du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
        g_KCa * (Parameters.E_K - v) +                          # I_KCa
        g_K * (Parameters.E_K - v) +                            # I_K
        g_sNa * (Parameters.E_Na - v) +                         # I_sNa
        g_Na * (Parameters.E_Na - v) +                          # I_Na
        g_l * (Parameters.E_l - v) +                            # I_l
        Parameters.g_GIRK(EtOh) * (Parameters.E_K - v)   # I_GIRK

    if t <= 30_000.0
        du[1] += Parameters.g_h(EtOh) * q * (Parameters.E_h - v)# I_h
    end

    du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, g_l, Parameters.E_Ca)

    du[3], du[4] = Equations.DA.gating_derivatives(v, h, q)
end

v_init = -60.0
u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
tspan = (0, 50_000.0)
prob = DE.ODEProblem(da_neuron!, u0, tspan, ())
sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1)

t = sol.t
v = sol[1, :]

v_plot = Plots.plot(t, v, xlabel = "Time (ms)", ylabel = "Voltage (mV)",label = "Voltage trace", color =:black, linewidth = 0.5, legend = :topright)

no_EtOh_I_h_mask = t .<= 20_000.0
no_EtOh_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[no_EtOh_I_h_mask] / 1000, v[no_EtOh_I_h_mask], -40.0)
modulation_plot = Plots.plot([0, 20_000.0], [no_EtOh_I_h_frequency, no_EtOh_I_h_frequency], label = "No EtOH, I_h present", ylabel = "Avg. Spike Frequency (Hz)", color = :blue, linewidth = 2.0)

EtOh_I_h_mask = 20_000.0 .<= t .<= 30_000.0
EtOh_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[EtOh_I_h_mask] / 1000, v[EtOh_I_h_mask], -40.0)
Plots.plot!(modulation_plot, [20_000.0, 30_000.0], [EtOh_I_h_frequency, EtOh_I_h_frequency], label = "EtOH, 1.5 g/kg, I_h present", color = :red, linewidth = 2.0)

no_EtOh_no_I_h_mask = 30_000.0 .<= t .<= 40_000.0
no_EtOh_no_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[no_EtOh_no_I_h_mask] / 1000, v[no_EtOh_no_I_h_mask], -40.0)
Plots.plot!(modulation_plot, [30_000.0, 40_000.0], [no_EtOh_no_I_h_frequency, no_EtOh_no_I_h_frequency], label = "No EtOH, I_h blocked", color = :green, linewidth = 2.0)

EtOh_no_I_h_mask = 40_000.0 .<= t .<= 50_000.0
EtOh_no_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[EtOh_no_I_h_mask] / 1000, v[EtOh_no_I_h_mask], -40.0)
Plots.plot!(modulation_plot, [40_000.0, 50_000.0], [EtOh_no_I_h_frequency, EtOh_no_I_h_frequency], label = "EtOH, 1.5 g/kg, I_h blocked", color = :orange, linewidth = 2.0)


plt = Plots.plot(modulation_plot, v_plot, layout = (2, 1), size=(800, 600), xlim=(10_000, 50_000), xticks=([10_000, 20_000, 30_000, 40_000, 50_000], ["10", "20", "30", "40", "50"]), xlabel = "Time (s)", legend = :topright)

Plots.savefig(plt, joinpath(@__DIR__, "figure_3_B.svg"))