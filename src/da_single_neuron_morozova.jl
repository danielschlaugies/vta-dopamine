import DifferentialEquations as DE
import Plots

ENV["QT_QPA_PLATFORM"] = "xcb"

const eps = 1e-5

function alpha_c(v) 
    if abs(v + 52) > eps
        -0.0032 * (v + 52) / (exp(-(v + 52) / 3) - 1)
    else
        -0.0032 * eps / (exp(-eps / 3) - 1)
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

h_inf(v) = 1 / (1 + exp((v + 95) / 8))
tau_h(v) = 625 * exp(0.075 * (v + 112)) / (1 + exp(0.083 * (v + 112)))

const g_bar_Ca = 2.5
const g_bar_KCa = 7.8
const g_bar_K = 1
const g_bar_sNa = 0.13
const g_bar_Na = 50
const g_bar_h = 0.2 # varies depending on EtOH concentration
const g_l = 0.18 # varies between each DA neuron from 0.13 to 0.23

const E_Ca = 50
const E_K = -90
const E_Na = 55
const E_l = -35
const E_h = -20

const K = 160

const beta = 0.00023
const zF = 0.019298 # two times Faraday's constant plus scaling
const PCa = 1.923 # pump rate, scaled


function DA!(du, u, p, t)
    v, Ca, Na, h = u

    g_Ca = g_bar_Ca * (alpha_c(v) / (alpha_c(v) + beta_c(v)))^4
    g_KCa = g_bar_KCa * Ca^4 / (Ca^4 + K^4)
    g_K = g_bar_K / (1 + exp(-(v + 10) / 7))
    g_sNa = g_bar_sNa / (1 + exp(-(v + 50) / 5))

    m = alpha_m(v) / (alpha_m(v) + beta_m(v))
    g_Na = g_bar_Na * m^3 * Na

    g_h = g_bar_h * h

    #dv/dt
    du[1] = g_Ca * (E_Ca - v) + (g_KCa + g_K) * (E_K - v) + g_sNa * (E_Na - v) + g_l * (E_l - v) + g_Na * (E_Na - v) + g_h * (E_h - v)

    #dCa/dt
    du[2] = (2 * beta / 0.2) * ((g_Ca + 0.1 * g_l) * (E_Ca - v) / zF - PCa * Ca)

    #dNa/dt
    du[3] = alpha_n(v) * (1 - Na) - beta_n(v) * Na

    #dh/dt
    du[4] = (h_inf(v) - h) / tau_h(v)
end

Na_inf(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))

# initial conditions
v_init = -60.0
Ca_init = 40.0
u_0 = [v_init, Ca_init, Na_inf(v_init), h_inf(v_init)]

TMax = 5000
tspan = (0, TMax)

prob = DE.ODEProblem(DA!, u_0, tspan, ())
sol = DE.solve(prob)

plt = Plots.plot(sol, idxs = 1, tspan = (0, 5000))
display(plt)

# plt2 = Plots.plot(sol, idxs = [2 ,3])
# display(plt2)

readline()