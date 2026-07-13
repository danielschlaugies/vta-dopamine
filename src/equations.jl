module Equations

export system!
export m_DA_steady, h_DA_steady, Q_steady
export n_steady, h_GABA_steady


include("parameters.jl")

### constants
# see Morozova Matlab implementation for choice of these, respectively Morozova 2016 paper
const EPS = 1e-5::Float64

const K = 160.0::Float64

const DA_max = 0.1::Float64     # maximum amount of DA released per spike, in mu M
const V_max = 0.004::Float64    # maximal rate of DA uptake in mu M / ms
const K_m = 0.2::Float64        # mu M

const Mg = 1.4::Float64
const me = 0.062::Float64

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
m_DA_steady(v) = alpha_m_DA(v) / (alpha_m_DA(v) + beta_m_DA(v))

@inline alpha_h_DA(v) = 0.07 * exp(-v / 20.0) 
@inline beta_h_DA(v) = 1.0 / (exp((30.0 - v) / 10.0) + 1.0)
h_DA_steady(v) = alpha_h_DA(v) / (alpha_h_DA(v) + beta_h_DA(v))

@inline Q(v) = 1.0 / (1.0 + exp((v + 70.0) / 10.0))
@inline tau_q(v) = 320.0 + 1850.0 * exp(-(v + 80.0) / 18.0)
Q_steady = Q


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
h_GABA_steady(v) = alpha_h_GABA(v) / (alpha_h_GABA(v) + beta_h_GABA(v))

@inline function alpha_n(v)
    if abs(v + 29.0) > EPS
        return 0.01 * (v + 29.0) / (1.0 - exp(-(v + 29.0) / 10.0))
    else
        return 0.01 * EPS / (1.0 - exp(-EPS / 10.0))
    end
end
@inline beta_n(v) = 0.0875 * exp(-(v + 39.0) / 80.0)
n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))


### general helper functions

# sigmoid for cumulative signal
@inline j(q) = 1.0 / (1.0 + exp(-(q - 9.0) / 1.3))


### ODE Function
# TODO: unfinished so far
# for individual DA neuron, the currents I_AMPA, I_NMDA and I_GABA are missing
# synaptic currents for GABA neurons are missing too
"""
    system!(du, u, p::Parameters.ModelParameters, t) 

Model's ODE function, uses ComponentArrays to distinguish between GABA and DA neurons and synaptic dynamics.

### Input

- `du`  -- placeholder vector for differentials, gets overwritten when function is called
- `u`   -- vector (or ComponentVector) holding current state of the model
- `p`   -- struct holding model parameters
- `t`   -- time (in ms)

### Output 

None
"""
function system!(du, u, p::Parameters.ModelParameters, t)
    ### EtOH dependent conductances
    g_h = Parameters.g_h(p.EtOH)
    g_GIRK = Parameters.g_GIRK(p.EtOH)
    g_AMPA_DA = Parameters.g_AMPA_DA(p.EtOH)
    g_GABA = Parameters.g_GABA(p.EtOH)

    idx_cumulative_signal = 1
    idx_s_act_AMPA = 2
    idx_s_des_AMPA = 3
    idx_s_act_NMDA = 4

    DA_start = 5
    DA_len = p.N_DA * 7 # N_DA x 7 matrix
    DA_end = DA_start + DA_len - 1

    GABA_START = DA_end + 1
    GABA_LEN = p.N_GABA * 4 # N_GABA * 4 matrix
    GABA_END = GABA_START + GABA_LEN - 1

    ### reshaping remaining part of u and du array
    da = reshape(@view(u[DA_start:DA_end]), p.N_DA, 7)
    dadt = reshape(@view(du[DA_start:DA_end]), p.N_DA, 7)

    gaba_arr = reshape(@view(u[GABA_START:GABA_END]), p.N_GABA, 4)
    dgabadt_arr = reshape(@view(du[GABA_START:GABA_END]), p.N_GABA, 4)

    ### synaptic input
    jj = j(u[idx_cumulative_signal])
    du[idx_cumulative_signal] = 0.0

    ### gating of activation and desensitization
    s_act_AMPA = u[idx_s_act_AMPA]
    s_des_AMPA = u[idx_s_des_AMPA]
    s_act_NMDA = u[idx_s_act_NMDA]
    du[idx_s_act_AMPA] = jj * (1.0 - s_act_AMPA) / Parameters.tau_act - (1.0 - jj) * s_act_AMPA / Parameters.tau_deact
    du[idx_s_act_NMDA] = jj * (1.0 - s_act_NMDA) / Parameters.tau_nact - (1.0 - jj) * s_act_NMDA / Parameters.tau_ndeact
    du[idx_s_des_AMPA] = (1.0 - jj) * (1.0 - s_des_AMPA) / Parameters.tau_desrel - jj * s_des_AMPA / Parameters.tau_des

    p_AMPA = s_act_AMPA * s_des_AMPA
    p_NMDA = s_act_NMDA

    ### DA neurons
    v_DA = @view da[:, 1]
    Ca = @view da[:, 2]
    S_D2 = @view da[:, 3]
    m_DA = @view da[:, 4]
    h_DA = @view da[:, 5]
    q = @view da[:, 6]
    DA = @view da[:, 7]

    dv_DAdt = @view dadt[:, 1]
    dCadt = @view dadt[:, 2]
    dS_D2dt = @view dadt[:, 3]
    dm_DAdt = @view dadt[:, 4]
    dh_DAdt = @view dadt[:, 5]
    dqdt = @view dadt[:, 6]
    dDAdt = @view dadt[:, 7]

    @inbounds for i in 1:p.N_DA
        v_i = v_DA[i]
        Ca_i = Ca[i]
        S_D2_i = S_D2[i]
        m_i = m_DA[i]
        h_i = h_DA[i]
        q_i = q[i]
        DA_i = DA[i]


        g_K = Parameters.g_bar_K / (1.0 + exp(-(v_i + 10.0) / 7.0))

        ac = alpha_c_DA(v_i)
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

        dv_DAdt[i] /= Parameters.c_m

        dCadt[i] = (2 * beta / r) * ((g_Ca + 0.1 * p.g_l[i]) * (Parameters.E_Ca - v_i) / zF - P_Ca * Ca_i)

        dS_D2dt[i] = (1.0 - S_D2_i) / 500.0

        dm_DAdt[i] = alpha_m_DA(v_i) * (1 - m_i) - beta_m_DA(v_i) * m_i
        dh_DAdt[i] = alpha_h_DA(v_i) * (1 - h_i) - beta_h_DA(v_i) * h_i

        # TODO: double check as this is different than whats written in the appendix of the paper, however this solution is stable around the equilibrium
        dqdt[i] = (Q(v_i) - q_i) / tau_q(v_i)

        dDAdt[i] = -DA_i * V_max / (K_m + DA_i)

    end

    ### GABA neurons
    v_GABA = @view gaba_arr[:, 1]
    n = @view gaba_arr[:, 2]
    h_GABA = @view gaba_arr[:, 3]
    GABA = @view gaba_arr[:, 4]

    dv_GABAdt = @view dgabadt_arr[:, 1]
    dndt = @view dgabadt_arr[:, 2]
    dh_GABAdt = @view dgabadt_arr[:, 3]
    dGABAdt = @view dgabadt_arr[:, 4]

    v_GABA_total = sum(v_GABA)

    @inbounds for i in 1:p.N_GABA
        v_i = v_GABA[i]
        n_i = n[i]
        h_i = h_GABA[i]
        GABA_i = GABA[i]

        am = alpha_m_GABA(v_i)
        m = am / (am + beta_m_GABA(v_i))

        g_NMDA = Parameters.g_bar_NMDA_GABA / (1.0 + 0.1 * Mg * exp(-me * v_i))

        dv_GABAdt[i] = Parameters.g_bar_Nag * m^3 * h_i * (Parameters.E_Na - v_i) +
            Parameters.g_bar_Kg * n_i^4 * (Parameters.E_K - v_i) +
            p.g_gl[i] * (Parameters.E_lg - v_i) +
            Parameters.g_el * (v_GABA_total - p.N_GABA * v_i) +
            Parameters.g_bar_AMPA_GABA * p_AMPA * (Parameters.E_AMPA - v_i) + # I_AMPA
            g_NMDA * p_NMDA * (Parameters.E_NMDA - v_i)                       # I_NMDA
            # 0.0             # TODO: add (external) synaptic currents

        dndt[i] = alpha_n(v_i) * (1.0 - n_i) - beta_n(v_i) * n_i
        dh_GABAdt[i] = alpha_h_GABA(v_i) * (1.0 - h_i) - beta_h_GABA(v_i) * h_i

        g_spike = 1.0 / (1.0 + exp(-v_i / 2.0))
        dGABAdt[i] = g_spike * (1.0 - GABA_i) / Parameters.tau_gact - (1.0 - g_spike) * GABA_i / Parameters.tau_gdeact
    end
    

end

end