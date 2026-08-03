module Equations

const EPS = 1e-5

module DA

using ..Equations: EPS

export m_inf, h_inf, q_inf
export ca_gating, k_ca_gating, k_gating, sNa_gating
export gating_derivatives
export Ca_differential
export DA_max, dopamine_differential

# Calcium channel
@inline function alpha_c(v::Float64)
    if abs(v + 52.0) > EPS
        return -0.0032 * (v + 52) / (exp(-(v + 52) / 3.0) - 1.0)
    else
        return -0.0032 * EPS / (exp(- EPS / 3.0) - 1.0)
    end
end
@inline beta_c(v::Float64) = 0.05 * exp(-(v + 57) / 40.0)
@inline function c_inf(v::Float64)
    ac = alpha_c(v)
    return ac / (ac + beta_c(v))
end
@inline ca_gating(v::Float64) = c_inf(v)^4

# Calcium dependent potassium
@inline function k_ca_gating(ca::Float64)
    ca4 = ca^4
    # see https://github.com/ModelDBRepository/206380/blob/master/DAneuronGABApopulationDB.cpp
    # for dissociation constant of 160 in Hill equation
    return ca4 / (ca4 + 160.0^4)
end

# Potassium
@inline k_gating(v::Float64) = 1.0 / (1.0 + exp(-(v +10.0) / 7.0))

# sub-threshold sodium
@inline sNa_gating(v::Float64) = 1.0 / (1.0 + exp(-(v + 50.0) / 5.0))

# Sodium channel
# WARNING: different from appendix of di Volo, taken from
# https://github.com/ModelDBRepository/206380/blob/master/DAneuronDB.cpp
@inline function alpha_m(v::Float64)
    if abs(v + 39.0) > EPS
        return -0.32 * (v + 39.0) / (exp(-(v + 39.0) / 4.0) - 1.0)
    else
        return -0.32 * EPS / (exp(-EPS / 4.0) - 1.0)
    end
end
@inline function beta_m(v::Float64) 
    if abs(v + 4.0) > EPS
        return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5.0) - 1.0)
    else
        return 0.28 * EPS / (exp(EPS / 5.0) - 1.0)
    end
end
@inline function m_inf(v::Float64)
    am = alpha_m(v)    
    return am / (am + beta_m(v))
end
@inline alpha_h(v::Float64) = 0.01 * exp(-(v + 47.0) / 18.0)
@inline beta_h(v::Float64) = 1.25 / (1.0 + exp(-(v + 24.0) / 5.0))
@inline function h_inf(v::Float64)
    ah = alpha_h(v) 
    return ah / (ah + beta_h(v))
end

# HCN channel
# TODO: reference Tateno uses slightly different values for tau_q
@inline Q(v::Float64) = 1 / (1 + exp((v + 70) / 10))
# this is in di Volo appendix
# @inline tau_q(v::Float64) = 320 + 1850 * exp(-(v + 80) / 18)
# this is in Tateno
@inline tau_q(v::Float64) = 550.0 + 1860 * exp(-((v + 83.6) / 19.4)^2)
const q_inf = Q

@inline function gating_derivatives(v::Float64, h::Float64, q::Float64)
    # in Ha 2013, activation of sodium current is assumed to be instantaneous and matches the with https://github.com/ModelDBRepository/206380/blob/master/DAneuronDB.cpp
    # dm = alpha_m(v) * (1.0 - m) - beta_m(v) * m
    dh = alpha_h(v) * (1.0 - h) - beta_h(v) * h
    # WARNING: seems to be the opposite sign than appendix of di Volo
    dq = (Q(v) - q) / tau_q(v)

    return dh, dq
end

@inline Ca_differential(Ca::Float64, v::Float64, g_Ca::Float64, g_l::Float64, E_Ca::Float64) = 2 * (0.00023 / 0.2) * ((g_Ca + 0.1 * g_l) * (E_Ca - v) / 0.019298 - 1.923077 * Ca)

const DA_max = 0.1::Float64
@inline dopamine_differential(DA::Float64) = -(0.004 * DA) / (0.2 + DA)


### end DA module
end

module GABA

using ..Equations: EPS

export m_inf, h_inf, n_inf
export gating_derivatives

# Sodium channel
@inline function alpha_m(v::Float64)
    if abs(v + 30) > EPS
        return 0.1 * (v + 30) / (1 - exp(-(v + 30) / 10))
    else
        return 0.1 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_m(v::Float64) = 4 * exp(-(v + 55) / 18)
@inline function m_inf(v::Float64)
    am = alpha_m(v)
    return am / (am + beta_m(v))
end

# Warning: alpha_h does not seem to work as reported in the appendix of di Volo
# this is taken from
# https://github.com/ModelDBRepository/206380/blob/master/DAneuronGABApopulationDB.cpp
@inline alpha_h(v::Float64) = 0.07 * exp(-(v + 53) / 20)
@inline beta_h(v::Float64) = 1 / (1 + exp(-(v + 23) / 10))
@inline function h_inf(v::Float64)
    ah = alpha_h(v)
    return ah / (ah + beta_h(v))
end

@inline function alpha_n(v::Float64)
    if abs(v + 29) > EPS
        return 0.01 * (v + 29) / (1 - exp(-(v + 29) / 10))
    else
        return 0.01 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_n(v::Float64) = 0.0875 * exp(-(v + 39) / 80)
@inline function n_inf(v::Float64)
    an = alpha_n(v) 
    return an / (an + beta_n(v))
end

@inline function gating_derivatives(v::Float64, n::Float64, h::Float64)
    dn = alpha_n(v) * (1.0 - n) - beta_n(v) * n
    # again, see https://github.com/ModelDBRepository/206380/blob/master/DAneuronGABApopulationDB.cpp for the additional factor of 5 
    # the factor of 5 is from the original reference Wang
    dh = 5 * (alpha_h(v) * (1.0 - h) - beta_h(v) * h)

    return dn, dh
end

### end GABA module
end

module Synapses
    
@inline nmda_gating(v::Float64) = 1.0 / (1.0 + 0.1 * 1.4 * exp(-0.062 * v))
end

### end Equations module
end
