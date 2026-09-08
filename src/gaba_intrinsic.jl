module GABAIntrinsic

using ..Parameters
using ..Equations

export gaba_intrinsic!

function gaba_intrinsic!(du, u, p, t)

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


end