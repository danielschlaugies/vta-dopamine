module SmallNetwork

using ..Parameters
using ..Equations

export small_network!, get_initial_conditions

const N_DA_EQUATIONS = 5
const DA_v_index = 1
const DA_Ca_index = 2
const DA_h_index = 3
const DA_q_index = 4
const DA_dopamine_index = 5

const N_GABA_EQUATIONS = 4
const GABA_v_index = 1
const GABA_n_index = 2
const GABA_h_index = 3
const GABA_GABA_index = 4

"""
    small_network!(du, u, p, t)

Computes the right-hand-side of the VTA dynamical system ODE.
The states are stored in a 3 + N_DA * `N_DA_EQUATIONS` + N_GABA * `N_GABA_EQUATIONS` long vector.
The first 3 dimensions hold activation and desensitization variables for synaptic input. 
The subarrays corresponding to DA respectively GABA equations are first converted to matrices, such that rows specify neuron indices and columns the variables (note that matrices in Julia are stored column-major). The variable indices are given as constants above.
In short: u = [s_act_AMPA, s_des_AMPA, s_act_NMDA, vec(DA), vec(GABA)],
where
    DA is a N_DA x 5 matrix with columns (v, Ca, h, q, dopamine) and
    GABA is N_GABA x 4 matrix with columns (v, n, h, GABA).

### Input

- `du`      -- array holding derivative at time `t`
- `u`       -- state vector of system at time t `t`
- `p`       -- model parameters
- `t`       -- time (in milliseconds)

### Output

none, but `du` is mutated to hold the derivative of the system at time t
"""
function small_network!(du, u, p, t)

    ### synaptic input
    j_index = clamp(round(Int64, t) + 1, firstindex(p.glu_input), lastindex(p.glu_input))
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
    v = @view DA_u[:, DA_v_index]
    Ca = @view DA_u[:, DA_Ca_index]
    h = @view DA_u[:, DA_h_index]
    q = @view DA_u[:, DA_q_index]
    dopamine = @view DA_u[:, DA_dopamine_index]

    dv = @view DA_du[:, DA_v_index]
    dCa = @view DA_du[:, DA_Ca_index]
    dh = @view DA_du[:, DA_h_index]
    dq = @view DA_du[:, DA_q_index]
    ddopamine = @view DA_du[:, DA_dopamine_index]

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

        # currents are of the form
        # (maximal conductance) * (gating respectively activation function(s)) * (reversal potential - v)
        # there is no additional need to normalize by membrane capacitance, as this is equal to 1 mu F / cm^2 for the di Volo model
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

        # this part models uptake only, i.e. solely the Michaelis Menten part, dopamine release must be implemented through callbacks
        ddopamine[i] = Equations.DA.dopamine_differential(dopamine[i])
    end

    ### GABA neurons
    v = @view GABA_u[:, GABA_v_index]
    n = @view GABA_u[:, GABA_n_index]
    h = @view GABA_u[:, GABA_h_index]
    GABA = @view GABA_u[:, GABA_GABA_index]
    
    dv = @view GABA_du[:, GABA_v_index]
    dn = @view GABA_du[:, GABA_n_index]
    dh = @view GABA_du[:, GABA_h_index]
    dGABA = @view GABA_du[:, GABA_GABA_index]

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

"""
    get_initial_conditions(p::ModelParameters)

Returns initial conditions for VTA model, matching dimensions specified modelstate variable.

### Input

- `p`       -- model parameters

### Output

Array of initial conditions.
"""
function get_initial_conditions(p::ModelParameters)
    u0 = zeros(3 + p.N_DA * N_DA_EQUATIONS + p.N_GABA * N_GABA_EQUATIONS)

    u0[1] = Parameters.s_act_AMPA_inf
    u0[2] = Parameters.s_des_AMPA_inf
    u0[3] = Parameters.s_act_NMDA_inf

    index_DA_start = 4
    index_DA_end = index_DA_start + p.N_DA * N_DA_EQUATIONS - 1
    u0_DA = reshape((@view u0[index_DA_start:index_DA_end]), p.N_DA, N_DA_EQUATIONS)

    u0_DA[:, DA_v_index] .= -60.0
    u0_DA[:, DA_Ca_index] .= 40.0
    u0_DA[:, DA_h_index] = Equations.DA.h_inf.(u0_DA[:, DA_v_index])
    u0_DA[:, DA_q_index] = Equations.DA.q_inf.(u0_DA[:, DA_v_index])


    index_GABA_start = index_DA_end + 1
    index_GABA_end = index_GABA_start + p.N_GABA * N_GABA_EQUATIONS - 1
    u0_GABA = reshape((@view u0[index_GABA_start:index_GABA_end]), p.N_GABA, N_GABA_EQUATIONS)

    u0_GABA[:, GABA_v_index] .= -40.0
    u0_GABA[:, GABA_n_index] = Equations.GABA.n_inf.(u0_GABA[:, GABA_v_index])
    u0_GABA[:, GABA_h_index] = Equations.GABA.h_inf.(u0_GABA[:, GABA_v_index])
    u0_GABA[:, GABA_GABA_index] = Parameters.GABA_inf.(u0_GABA[:, GABA_v_index])

    return u0
end

### end module
end