import OrdinaryDiffEq as DE
import Plots
using LaTeXStrings

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

const EtOH = 0.0
const eps = 1e-5

function di_volo_alpha_m(v)
    if abs(v + 25.0) > eps
        return 0.1 * (v + 25.0) / (exp((v + 25.0) / 10) - 1.0)
    else
        return 0.1 * eps / (exp(eps / 10) - 1.0)
    end
end
di_volo_beta_m(v) = 4.0 * exp(v / 18.0)

di_volo_alpha_h(v) = 0.07 * exp(v / 20.0)
di_volo_beta_h(v) = 1.0 / (exp((v + 30.0) / 10.0) + 1)

function di_volo_da!(du, u, p, t)
    v, Ca, m, h, q = u


    # g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v)
    ac = Equations.DA.alpha_c(v)
    g_Ca = Parameters.g_bar_Ca * ac^4 / (ac^4 + Equations.DA.beta_c(v)^4)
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
        Parameters.g_h(EtOH) * q * (Parameters.E_h - v) +       # I_h
        Parameters.g_GIRK(EtOH) * (Parameters.E_K - v)   # I_GIRK

    #dCa/dt
    du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, p, Parameters.E_Ca)

    #dm/dt
    du[3] = di_volo_alpha_m(v) * (1.0 - m) - di_volo_beta_m(v) * m

    #dh/dt
    du[4] = di_volo_alpha_h(v) * (1.0 - h) - di_volo_beta_h(v) * h

    #dq/dt
    du[5] = (Equations.DA.Q(v) - q) / Equations.DA.tau_q(v)
end

Tmax = 20_000.0
u0 = zeros(5)
u0[1] = -60.0
u0[2] = 40.0
u0[3] = di_volo_alpha_m(u0[1]) / (di_volo_alpha_m(u0[1]) + di_volo_beta_m(u0[1]))
u0[4] = di_volo_alpha_h(u0[1]) / (di_volo_alpha_h(u0[1]) + di_volo_beta_h(u0[1]))
u0[5] = Equations.DA.Q(u0[1])

prob = DE.ODEProblem(di_volo_da!, u0, (0.0, Tmax), 0.18)
sol = DE.solve(prob)

