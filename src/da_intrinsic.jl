module DAIntrinsic

using ..Parameters
using ..Equations

export da_intrinsic!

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
        Parameters.denormalized_g_h(0.0) * q * (Parameters.E_h - v) +       # I_h
        Parameters.denormalized_g_GIRK(0.0) * (Parameters.E_K - v)          # I_GIRK

    #dCa/dt
    du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, p, Parameters.E_Ca)

    du[3], du[4] = Equations.DA.gating_derivatives(v, h, q)
end

end