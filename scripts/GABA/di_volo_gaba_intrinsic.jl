import OrdinaryDiffEq as DE
import Plots
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

const eps = 1e-5

di_volo_alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
di_volo_beta_h(v) = 1 / (exp(-(v + 23.0) / 10.0) + 1)

function di_volo_gaba(du, u, p, t)

    v, h, n = u

    g_lg = p

    m_inf = Equations.GABA.m_inf(v)
    du[1] = g_lg * (Parameters.E_lg - v) + # I_l
        Parameters.g_bar_Nag * m_inf^3 * h * (Parameters.E_Na - v) + # I_Na
        Parameters.g_bar_Kg * n^4 * (Parameters.E_K - v) #

    # dh/dt
    du[2] = di_volo_alpha_h(v) * (1.0 - h) - di_volo_beta_h(v) * h
    # du[2] = 5 * (Equations.GABA.alpha_h(v) * (1 - h) - Equations.GABA.beta_h(v) * h)
    # dn/dt
    du[3] = Equations.GABA.alpha_n(v) * (1.0 - n) - Equations.GABA.beta_n(v) * n

end

Tmax = 20_000.0
u0 = zeros(3)
u0[1] = -40.0
u0[2] = di_volo_alpha_h(u0[1]) / (di_volo_alpha_h(u0[1]) + di_volo_beta_h(u0[1]))
u0[3] = Equations.GABA.n_inf(u0[1])

prob = DE.ODEProblem(di_volo_gaba, u0, (0.0, Tmax), 0.05)
sol = DE.solve(prob)