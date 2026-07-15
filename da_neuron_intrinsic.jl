import OrdinaryDiffEq as DE
import Plots

using BenchmarkTools

ENV["QT_QPA_PLATFORM"] = "xcb"

struct DAParameters{T<:AbstractFloat}
    c_m::T

    g_bar_K::T
    g_bar_Ca::T
    g_bar_KCa::T
    g_bar_sNa::T
    g_l::T
    g_bar_Na::T

    E_h::T
    E_K::T
    E_Ca::T
    E_Na::T
    E_l::T

    P_0_g_h::T
    P_M_g_h::T
    P_0_g_GIRK::T
    P_M_g_GIRK::T

    EtOH::T
end

const EPS = 1e-5


const K = 160.0

@inline function alpha_c(v)
    if abs(v + 52) > EPS
        return -0.0032 * (v + 52) / (exp(-(v + 52) / 3) - 1)
    else
        return -0.0032 * EPS / (exp(- EPS / 3) - 1)
    end
end
@inline beta_c(v) = 0.05 * exp(-(v + 57) / 40)

# Note that alpha_m, beta_m, alpha_h and beta_h use different signs in V compared to the appendix of the paper
# double check this, but it seems to work this way
@inline function alpha_m(v)
    if abs(v - 25) > EPS
        return 0.1 * (25 - v) / (exp((25 - v) / 10) - 1)
    else
        return 0.1 * EPS / (exp(EPS / 10) - 1)
    end
end
@inline beta_m(v) = 4 * exp(-v/18)

@inline alpha_h(v) = 0.07 * exp(-v / 20) 
@inline beta_h(v) = 1 / (exp((30 - v) / 10) + 1)

@inline Q(v) = 1 / (1 + exp((v + 70) / 10))
@inline tau_q(v) = 320 + 1850 * exp(-(v + 80) / 18)

function da!(du, u, p::DAParameters, t)

    v, Ca, S_D2, m, h, q = u

    g_Ca = p.g_bar_Ca * (alpha_c(v) / (alpha_c(v) + beta_c(v)))^4
    I_Ca = g_Ca * (p.E_Ca - v)

    # Morozova 2016 Matlab implementation assumes constant K concentration of 160
    g_KCa = p.g_bar_KCa * (Ca^4 / (Ca^4 + K^4))
    # In Morozova 2016 the equations yields E_KCa = E_K
    I_KCa = g_KCa * (p.E_K - v)

    g_K = p.g_bar_K / (1 + exp(-(v + 10) / 7))
    I_K = g_K * (p.E_K - v)

    g_sNa = p.g_bar_sNa / (1 + exp(-(v + 50) / 5))
    # In Morozova 2016, E_sNa = E_Na
    I_sNa = g_sNa * (p.E_Na - v)

    # assuming g_bar_Na = g_Na
    m = alpha_m(v) / (alpha_m(v) + beta_m(v))
    I_Na = p.g_bar_Na * m^3 * h * (p.E_Na - v)

    I_l = p.g_l * (p.E_l - v)

    g_h = p.P_0_g_h + (p.P_M_g_h - p.P_0_g_h) / (1 + exp(-(p.EtOH - 0.4) / 0.1))
    I_h = g_h * q * (p.E_h - v)

    g_GIRK = p.P_0_g_GIRK + (p.P_M_g_GIRK - p.P_0_g_GIRK) / (1 + exp(-(p.EtOH - 0.4) / 0.1))
    I_GIRK = g_GIRK * S_D2 * (p.E_K - v)

    #v
    du[1] = I_K + I_Ca + I_KCa + I_sNa + I_GIRK + I_h + I_l + I_Na

    #Ca
    # 2 * Faraday's constant, this is hacky for now
    # TODO double check units here, especially micro, milli conversion etc
    # as of now most constants / unit prefixes are taken from Morozova Matlab implementation
    du[2] = 2 * (0.00023 / 0.2) * ( (g_Ca + 0.1 * p.g_l)  * (p.E_Ca - v) / 0.019298 - 1.923 * Ca)

    #S_D2
    du[3] = (1 - S_D2) / 500

    #m
    du[4] = alpha_m(v) * (1 - m) - beta_m(v) * m

    #h
    du[5] = alpha_h(v) * (1 - h) - beta_h(v) * h

    #q
    # TODO: might be a typo in the paper? i.e. want opposite sign, otherwise q drifts away from steady state
    du[6] = -(q - Q(v)) / tau_q(v)

end


const p = DAParameters(
    1.,

    1.,
    2.5,
    7.8,
    0.13,
    0.18,
    50.,
#
    -20.,
    -90.,
    50.,
    55.,
    -35.,
#
    0.2,
    0.8,
    0.08,
    0.1,

    # zero alcohol
    0.
)

# initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
v_init = -60.0

m_steady(v) = alpha_m(v) / (alpha_m(v) + beta_m(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

u0 = [v_init, 40.0, 1.0, m_steady(v_init), h_steady(v_init),Q(v_init)]
# tspan = (0, 5000)
tspan = (0, 5000)

prob = DE.ODEProblem(da!, u0, tspan, p)
sol = DE.solve(prob)
# @btime DE.solve(prob);

# print(sol)

plt = Plots.plot(sol, idxs = [1])
display(plt)