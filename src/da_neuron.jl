import DifferentialEquations as DE
import Plots

ENV["QT_QPA_PLATFORM"] = "xcb"

# Na is implemented as in Morozova 2016

struct DAParameters
    c_m::AbstractFloat

    g_bar_K::AbstractFloat
    g_bar_Ca::AbstractFloat
    g_bar_KCa::AbstractFloat
    g_bar_sNa::AbstractFloat
    g_l::AbstractFloat
    g_bar_Na::AbstractFloat

    E_h::AbstractFloat
    E_K::AbstractFloat
    E_Ca::AbstractFloat
    E_Na::AbstractFloat
    E_l::AbstractFloat

    P_0_g_h::AbstractFloat
    P_M_g_h::AbstractFloat
    P_0_g_GIRK::AbstractFloat
    P_M_g_GIRK::AbstractFloat

    EtOH::AbstractFloat
end

const eps = 1e-5

function alpha_c(v)
    if abs(v + 52) > eps
        return -0.0032 * (v + 52) / (exp(-(v + 52) / 3) - 1)
    else
        return -0.0032 * eps / (exp(- eps / 3) - 1)
    end
end
beta_c(v) = 0.05 * exp(-(v + 57) / 40)

function alpha_m(v)
    if abs(v + 39) > eps
        -0.32 * (v + 39) / (exp(-(v + 39) / 4) - 1)
    else
        -0.32 * eps / (exp(-eps / 4) - 1)
    end
end
function beta_m(v)
    if abs(v + 4) > eps
        0.28 * (v + 4) / (exp((v + 4) / 5) - 1)
    else
        0.28 * eps / (exp(eps / 5) - 1)
    end
end

alpha_n(v) = 0.2 * 0.05 * exp(-(v + 47) / 18)
beta_n(v) = 25 * 0.05 / (1 + exp(-(v + 24) / 5))

Q(v) = 1 / (1 + exp((v + 70) / 10))
tau_q(v) = 320 + 1850 * exp(-(v + 80) / 18)

function da!(du, u, p::DAParameters, t)

    v, Ca, S_D2, Na, q = u

    g_Ca = p.g_bar_Ca * (alpha_c(v) / (alpha_c(v) + beta_c(v)))^4
    I_Ca = g_Ca * (p.E_Ca - v)

    # Morozova 2016 Matlab implementation assumes constant K concentration of 160
    K = 160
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
    I_Na = p.g_bar_Na * m^3 * Na * (p.E_Na - v)

    I_l = p.g_l * (p.E_l - v)

    g_h = p.P_0_g_h + (p.P_M_g_h - p.P_0_g_h) / (1 + exp(-(p.EtOH - 0.4) / 0.1))
    I_h = g_h * q * (p.E_h - v)

    g_GIRK = p.P_0_g_GIRK + (p.P_M_g_GIRK - p.P_0_g_GIRK) / (1 + exp(-(p.EtOH - 0.4) / 0.1))
    I_GIRK = g_GIRK * S_D2 * (p.E_K - v)

    #v
    du[1] = I_K + I_Ca + I_KCa + I_sNa + I_GIRK + I_h + I_l + I_Na
    # du[1] = I_K + I_Ca + I_KCa + I_sNa +  I_h + I_l + I_Na

    #Ca
    # 2 * Faraday's constant, this is hacky for now
    # TODO double check units here, especially micro, milli conversion etc
    # as of now most constants / unit prefixes are taken from Morozova Matlab implementation
    du[2] = 2 * (0.00023 / 0.2) * ( (g_Ca + 0.1 * p.g_l)  * (p.E_Ca - v) / 0.019298 - 1.923 * Ca)

    #S_D2
    du[3] = (1 - S_D2) / 500

    #Na
    du[4] = alpha_n(v) * (1 - Na) - beta_n(v) * Na

    #q
    # TODO: might be a typo in the paper? i.e. want opposite sign, otherwise q drifts away from steady state
    du[5] = -(q - Q(v)) / tau_q(v)

end


const p = DAParameters(
    1,

    1,
    2.5,
    7.8,
    0.13,
    0.18,
    50,
#
    -20,
    -90,
    50,
    55,
    -35,
#
    0.2,
    0.8,
    0.08,
    0.1,

    # zero alcohol
    0
)

### PLOT dv/dt

# v_range = LinRange(-80.0, 20, 100)
# du = zeros(size(v_range))

# for (i, v) in enumerate(v_range)
#     ddu = zeros(6)
#     u_state = [v, 40, 1.0, m_steady(v), h_steady(v), Q(v)]

#     da!(ddu, u_state, p, 0)
#     du[i] = ddu[1]
# end

# pp = Plots.plot(v_range, du, xlabel="v (mV)", ylabel="dv/dt")
# display(pp)
# readline()


### SOLVE ODE PROBLEM

# initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
v_init = -60.0



Na_inf(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))

u0 = [v_init, 40.0, 1.0, Na_inf(v_init), Q(v_init)]
# tspan = (0, 5000)
tspan = (0, 5000)

prob = DE.ODEProblem(da!, u0, tspan, p)
sol = DE.solve(prob)

# print(sol)

plt = Plots.plot(sol, idxs = [1])
display(plt)
readline()