module SmallNetwork

export small_network!, get_initial_conditions

using ..Parameters
using ..Equations

export small_network!, get_initial_conditions

const EtOH = 0.0

# derived parameters
# const g_h = Parameters.g_h(EtOH)
# const g_GIRK = Parameters.g_GIRK(EtOH)
# const g_AMPA_DA = Parameters.g_AMPA_DA(EtOH)
# const g_GABA = Parameters.g_GABA(EtOH)

const N_DA_EQUATIONS = 5
const N_GABA_EQUATIONS = 4

function small_network!(du, u, p, t)

    ### synaptic input
    j_index = clamp(floor(Int64, t) + 1, firstindex(p.glu_input), lastindex(p.glu_input))
    j_t = @inbounds p.glu_input[j_index]

    # AMPA activation and desensitization
    s_act_AMPA = u[1]
    s_des_AMPA = u[2]
    du[1], du[2] = Parameters.AMPA_activation_desensitization(j_t, s_act_AMPA, s_des_AMPA)
    p_AMPA = s_act_AMPA * s_des_AMPA 

    # NMDA activation
    s_act_NMDA = u[3]
    du[3] = Parameters.NMDA_activation(j_t, s_act_NMDA)
    p_NMDA = s_act_NMDA
    

    # setup du and u layout for DA and GABA part
    index_DA_start = 4
    index_DA_end = index_DA_start + p.N_DA * N_DA_EQUATIONS - 1

    DA_u = reshape((@view u[index_DA_start:index_DA_end]), p.N_DA, N_DA_EQUATIONS)
    DA_du = reshape((@view du[index_DA_start:index_DA_end]), p.N_DA, N_DA_EQUATIONS)

    index_GABA_start = index_DA_end + 1
    index_GABA_end = index_GABA_start + p.N_GABA * N_GABA_EQUATIONS - 1
    
    GABA_u = reshape((@view u[index_GABA_start:index_GABA_end]), p.N_GABA, N_GABA_EQUATIONS)
    GABA_du = reshape((@view du[index_GABA_start:index_GABA_end]), p.N_GABA, N_GABA_EQUATIONS)

    ### DA Neurons
    v = @view DA_u[:, 1]
    Ca = @view DA_u[:, 2]
    h = @view DA_u[:, 3]
    q = @view DA_u[:, 4]
    # empty placeholder for now
    dopamine = @view DA_u[:, 5]

    dv = @view DA_du[:, 1]
    dCa = @view DA_du[:, 2]
    dh = @view DA_du[:, 3]
    dq = @view DA_du[:, 4]
    ddopamine = @view DA_du[:, 5]

    @inbounds for i in 1:p.N_DA
        GABA = 0.0
        for j in 1:10
            GABA += GABA_u[p.GABA_DA_connections[j, i], 4]
        end

        GABA /= 10.0

        v_i = v[i]
        Ca_i = Ca[i]

        g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v_i)
        m_i = Equations.DA.m_inf(v_i)

        dv[i] = Parameters.g_bar_K * Equations.DA.k_gating(v_i) * (Parameters.E_K - v_i) +                          # I_K
            g_Ca * (Parameters.E_Ca - v_i) +                                                                        # I_Ca
            Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca_i) * (Parameters.E_K - v_i) +                        # I_KCa
            Parameters.g_bar_sNa * Equations.DA.sNa_gating(v_i) * (Parameters.E_Na - v_i) +                         # I_sNa
            p.g_GIRK * (Parameters.E_K - v_i) +                                                                       # I_GIRK, technically should inlcude S_D2 part but this is 1 anyway if not dependend on DA concentration
            p.g_h * q[i] * (Parameters.E_h - v_i) +                                                                   # I_h
            p.g_l[i] * (Parameters.E_l - v_i) +                                                                     # I_l
            Parameters.g_bar_Na * m_i^3 * h[i] * (Parameters.E_Na - v_i) +                                         # I_Na
            p.g_AMPA_DA * p_AMPA * (Parameters.E_AMPA - v_i) +                                                        # I_AMPA
            Parameters.g_bar_NMDA_DA * Equations.Synapses.nmda_gating(v_i) * p_NMDA * (Parameters.E_NMDA - v_i) +   # I_NMDA
            p.g_GABA * GABA * (Parameters.E_GABA - v_i)                                                               # I_GABA
        
        dCa[i] = Equations.DA.Ca_differential(Ca_i, v_i, g_Ca, p.g_l[i], Parameters.E_Ca)

        dh[i], dq[i] = Equations.DA.gating_derivatives(v_i, h[i], q[i])

        ddopamine[i] = Equations.DA.dopamine_differential(dopamine[i])
    end

    ### GABA neurons
    v = @view GABA_u[:, 1]
    n = @view GABA_u[:, 2]
    h = @view GABA_u[:, 3]
    GABA = @view GABA_u[:, 4]
    
    dv = @view GABA_du[:, 1]
    dn = @view GABA_du[:, 2]
    dh = @view GABA_du[:, 3]
    dGABA = @view GABA_du[:, 4]

    v_gaba_average = sum(v) / p.N_GABA

    @inbounds for i in 1:p.N_GABA
        v_i = v[i]

        dv[i] = Parameters.g_bar_Nag * Equations.GABA.m_inf(v_i)^3 * h[i] * (Parameters.E_Na - v_i) +               # I_Na
            Parameters.g_bar_Kg * n[i]^4 * (Parameters.E_K - v_i) +                                                 # I_K
            p.g_gl[i] * (Parameters.E_lg - v_i) +                                                                   # I_l
            Parameters.g_el * (v_gaba_average - v_i) +                                                              # I_el
            Parameters.g_bar_NMDA_GABA * Equations.Synapses.nmda_gating(v_i) * p_NMDA * (Parameters.E_NMDA - v_i) +     # I_NMDA
            Parameters.g_bar_AMPA_GABA * p_AMPA * (Parameters.E_AMPA - v_i) 

        dn[i], dh[i] = Equations.GABA.gating_derivatives(v_i, n[i], h[i])

        dGABA[i] = Parameters.GABA_gating_differential(v_i, GABA[i])
    end
end

function get_initial_conditions(p)
    u0 = zeros(3 + p.N_DA * N_DA_EQUATIONS + p.N_GABA * N_GABA_EQUATIONS)

    u0[1] = Parameters.s_act_AMPA_inf
    u0[2] = Parameters.s_des_AMPA_inf
    u0[3] = Parameters.s_act_NMDA_inf

    index_DA_start = 4
    index_DA_end = index_DA_start + p.N_DA * N_DA_EQUATIONS - 1
    u0_DA = reshape((@view u0[index_DA_start:index_DA_end]), p.N_DA, N_DA_EQUATIONS)

    u0_DA[:, 1] .= -60.0
    u0_DA[:, 2] .= 40.0
    u0_DA[:, 3] = Equations.DA.h_inf.(u0_DA[:, 1])
    u0_DA[:, 4] = Equations.DA.q_inf.(u0_DA[:, 1])


    index_GABA_start = index_DA_end + 1
    index_GABA_end = index_GABA_start + p.N_GABA * N_GABA_EQUATIONS - 1
    u0_GABA = reshape((@view u0[index_GABA_start:index_GABA_end]), p.N_GABA, N_GABA_EQUATIONS)

    u0_GABA[:, 1] .= -40.0
    u0_GABA[:, 2] = Equations.GABA.n_inf.(u0_GABA[:, 1])
    u0_GABA[:, 3] = Equations.GABA.h_inf.(u0_GABA[:, 1])
    u0_GABA[:, 4] = Parameters.GABA_inf.(u0_GABA[:, 1])

    return u0
end

### end module
end