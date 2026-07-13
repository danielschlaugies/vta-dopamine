module Equations

include("parameters.jl")

### constants
# see Morozova Matlab implementation for choice of these, respectively Morozova 2016 paper
const EPS = 1e-5::Float64
const K = 160.0::Float64
const DA_max = 0.1::Float64     # maximum amount of DA released per spike, in mu M
const beta = 0.00023::Float64   # used in dCa/dt calculation
const r = 0.2::Float64
const zF = 0.019298::Float64    # valence of calcium times Faraday's constant
const P_Ca = 1.923::Float64     # maximum rate of calcium removal trough pump


### helper functions for DA neurons
@inline function alpha_c_DA(v)
    if abs(v + 52.0) > EPS
        return -0.0032 * (v + 52.0) / (exp(-(v + 52.0) / 3.0) - 1.0)
    else
        return -0.0032 * EPS / (exp(- EPS / 3.0) - 1.0)
    end
end
@inline beta_c_DA(v) = 0.05 * exp(-(v + 57.0) / 40.0)

# Note that alpha_m_DA, beta_m_DA, alpha_h_DA and beta_h_DA use different signs in V compared to the appendix of the paper
# double check this, but it seems to work this way
@inline function alpha_m_DA(v)
    if abs(v - 25.0) > EPS
        return 0.1 * (25.0 - v) / (exp((25.0 - v) / 10.0) - 1.0)
    else
        return 0.1 * EPS / (exp(EPS / 10.0) - 1.0)
    end
end
@inline beta_m_DA(v) = 4.0 * exp(-v / 18.0)

@inline alpha_h_DA(v) = 0.07 * exp(-v / 20.0) 
@inline beta_h_DA(v) = 1.0 / (exp((30.0 - v) / 10.0) + 1.0)

@inline Q(v) = 1.0 / (1.0 + exp((v + 70.0) / 10.0))
@inline tau_q(v) = 320.0 + 1850.0 * exp(-(v + 80.0) / 18.0)


### helper functions for GABA neurons
@inline function alpha_m_GABA(v)
    if abs(v + 30.0) > EPS
        return 0.1 * (v + 30.0) / (1.0 - exp(-(v + 30.0) / 10.0))
    else
        return 0.1 * EPS / (1.0 - exp(-EPS / 10.0))
    end
end
@inline beta_m_GABA(v) = 4.0 * exp(-(v + 55.0) / 18.0)

@inline alpha_h_GABA(v) = 0.01 * exp(-(v + 47.0) / 18.0)
@inline beta_h_GABA(v) = 1.0 / (1.0 + exp(-(v + 23.0) / 10.0))

@inline function alpha_n(v)
    if abs(v + 29.0) > EPS
        return 0.01 * (v + 29.0) / (1.0 - exp(-(v + 29.0) / 10.0))
    else
        return 0.01 * EPS / (1.0 - exp(-EPS / 10.0))
    end
end
@inline beta_n_GABA(v) = 0.0875 * exp(-(v + 39.0) / 80.0)


### general helper functions

# sigmoid for cumulative signal
@inline j(q) = 1.0 / (1.0 + exp(-(q - 9.0) / 1.3))


### ODE Function
# TODO: unfinished so far
# for individual DA neuron, the currents I_AMPA, I_NMDA and I_GABA are missing
# for individual DA neuron, the differential equations for s_act_AMPA, s_des_AMPA, s_act_NMDA are missing
# for individual DA neuron, the differential equation for dopamine is missing, as well as the population dopamine

"""
    system!(du, u, p::Parameters.ModelParameters, t) 

Model's ODE function, uses ComponentArrays to distinguish between GABA and DA neurons.

### Input

- `du`  -- placeholder vector for differentials, gets overwritten when function is called
- `u`   -- vector (or ComponentVector) holding current state of the model
- `p`   -- struct holding model parameters
- `t`   -- time (in ms)

### Output 

None
"""
function system!(du, u, p::Parameters.ModelParameters, t)
    # EtOH dependent conductances
    g_h = Parameters.g_h(p.EtOH)
    g_GIRK = Parameters.g_GIRK(p.EtOH)
    g_AMPA_DA = Parameters.g_AMPA_DA(p.EtOH)
    g_GABA = Parameters.g_GABA(p.EtOH)

    # synaptic input
    j = j(p.dynamic_state.cumulative_signal)

    ### DA neurons
    # TODO add activation and desensitization for AMPA and NMDA
    v_DA = @view u.da[:, 1]
    Ca = @view u.da[:, 2]
    S_D2 = @view u.da[:, 3]
    m_DA = @view u.da[:, 4]
    h_DA = @view u.da[:, 5]
    q = @view u.da[:, 6]

    dv_DAdt = @view du.da[:, 1]
    dCadt = @view du.da[:, 2]
    dS_D2dt = @view du.da[:, 3]
    dm_DAdt = @view du.da[:, 4]
    dh_DAdt = @view du.da[:, 5]
    dqdt = @view du.da[:, 6]

    # TODO: add @inbounds
    for i in 1:p.N_DA
        v_i = v_DA[i]
        Ca_i = Ca[i]
        S_D2_i = S_D2[i]
        m_i = m_DA[i]
        h_i = h_DA[i]
        q_i = q[i]


        g_K = Parameters.g_bar_K / (1.0 + exp(-(v_i + 10.0) / 7.0))

        ac = alpha_c_DA(vi)
        # TODO: technically this is different than described in paper (appendix) and Morozova 2016, however follows the Matlab implementation of Morozova 2016
        g_Ca = Parameters.g_bar_Ca * (ac / (ac + beta_c_DA(v_i)))^4

        Ca4 = Ca_i^4
        g_KCa = Parameters.g_bar_KCa * (Ca4 / (Ca4 + K^4))

        g_sNa = Parameters.g_bar_sNa / (1.0 + exp(-(v_i + 50.0) / 5.0)) 

        g_Na = Parameters.g_bar_Na * m_i^3 * h_i

        dv_DAdt[i] = g_K * (Parameters.E_K - v_i) +     # I_K
            g_Ca * (Parameters.E_Ca - v_i) +            # I_Ca
            g_KCa * (Parameters.E_K - v_i) +            # I_KCa
            g_sNa * (Parameters.E_Na - v_i) +           # I_sNa
            g_GIRK * S_D2_i * (Parameters.E_K - v_i) +  # I_GIRK
            g_h * q_i * (Parameters.E_h - v_i) +        # I_h
            p.g_l[i] * (Parameters.E_l - v_i) +         # I_leak
            g_Na * (Parameters.E_Na - v_i) +            # I_Na
            0.0 +                                       # TODO: I_AMPA
            0.0 +                                       # TODO: I_NMDA
            0.0                                         # TODO: I_GABA

        dCadt[i] = (2 * beta / r) * ((g_Ca + 0.1 * p.g_l[i]) * (Parameters.E_Ca - v_i) / zF - P_Ca * Ca_i)

        dS_D2dt[i] = (1.0 - S_D2_i) / 500.0

        dm_DAdt[i] = alpha_m_DA(v_i) * (1 - m_i) - beta_m_DA(v_i) * m_i
        dh_DAdt[i] = alpha_h_DA(v_i) * (1 - h_i) - beta_h_DA(v_i) * h_i

        # TODO: double check as this is different than whats written in the appendix of the paper, however this solution is stable around the equilibrium
        dqdt[i] = (Q(v_i) - q_i) / tau_q(v_i)

    end

    ### GABA neurons


    

end

end