import OrdinaryDiffEq as DE
import Plots

include("parameters.jl")


ENV["QT_QPA_PLATFORM"] = "xcb"

const EPS = 1e-5

# to compute g_Ca
const k = 160.0

# I_h and I_GIRK depend on ethanol concentration
const EtOh = 0.0

# Ca differential
const beta = 0.00023 
const r = 0.2
const zF = 0.019298
const PCa = 1.9231

@inline function alpha_c(v)
    if abs(v + 52.0) > EPS
        return -0.0032 * (v + 52) / (exp(-(v + 52) / 3.0) - 1.0)
    else
        return -0.0032 * EPS / (exp(- EPS / 3.0) - 1.0)
    end
end
@inline beta_c(v) = 0.05 * exp(-(v + 57) / 40.0)

@inline function alpha_m(v)
    if abs(v + 39.0) > EPS
        return -0.32 * (v + 39.0) / (exp(-(v + 39.0) / 4.0) - 1.0)
    else
        return -0.32 * EPS / (exp(-EPS / 4.0) - 1.0)
    end
end
@inline function beta_m(v) 
    if abs(v + 4.0) > EPS
        return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5.0) - 1.0)
    else
        return 0.28 * EPS / (exp(EPS / 5.0) - 1.0)
    end
end

@inline alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
@inline beta_h(v) = 1.25 / (1.0 + exp(-(v + 24.0) / 5.0))


@inline Q(v) = 1 / (1 + exp((v + 70) / 10))
@inline tau_q(v) = 320 + 1850 * exp(-(v + 80) / 18)

function da!(du, u, p, t)

    v, Ca, S_D2, m, h, q = u

    g_Ca = Parameters.g_bar_Ca * (alpha_c(v) / (alpha_c(v) + beta_c(v)))^4
    g_KCa = Parameters.g_bar_KCa * Ca^4 / (Ca^4 + k^4)
    g_K = Parameters.g_bar_K / (1.0 + exp(-(v + 10.0) / 7.0))
    g_sNa = Parameters.g_bar_sNa / (1.0 + exp(-(v + 50.0) / 5.0))
    g_Na = Parameters.g_bar_Na * m^3 * h
    g_l = 0.18

    #dv/dt
    du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
        g_KCa * (Parameters.E_K - v) +                          # I_KCa
        g_K * (Parameters.E_K - v) +                            # I_K
        g_sNa * (Parameters.E_Na - v) +                         # I_sNa
        g_Na * (Parameters.E_Na - v) +                          # I_Na
        g_l * (Parameters.E_l - v) +                            # I_l
        Parameters.g_h(EtOh) * q * (Parameters.E_h - v) +       # I_h
        Parameters.g_GIRK(EtOh) * S_D2 * (Parameters.E_K - v)   # I_GIRK

    # I_NMDA
    if t <= 4000.0 || t >= 6000.0
        g_NMDA = Parameters.g_bar_NMDA_DA / (1.0 + 0.1 * 1.3 * exp(-0.062 * v))
        # see the activation desensitization plot for value of P_NMDA = 0.03
        du[1] += g_NMDA * 0.03 * (Parameters.E_NMDA - v)
    end
    # I_GABA
    if t <= 1500.0 || t >= 3000.0
        # value of 0.2 is heuristic
        du[1] += Parameters.g_GABA(EtOh) * 0.2 * (Parameters.E_GABA - v)
    end

    #dCa/dt
    du[2] = 2 * (beta / r) * ((g_Ca + 0.1 * g_l) * (Parameters.E_Ca - v) / zF - PCa * Ca)

    #dS_D2/dt
    du[3] = (1 - S_D2) / 500

    #dm/dt
    du[4] = alpha_m(v) * (1.0 - m) - beta_m(v) * m

    #dh/dt
    du[5] = alpha_h(v) * (1.0 - h) - beta_h(v) * h

    #dq/dt
    du[6] = (Q(v) - q) / tau_q(v)

end


# initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
v_init = -60.0

m_steady(v) = alpha_m(v) / (alpha_m(v) + beta_m(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

u0 = [v_init, 40.0, 1.0, m_steady(v_init), h_steady(v_init), Q(v_init)]
tspan = (0, 8000)

prob = DE.ODEProblem(da!, u0, tspan, ())
sol = DE.solve(prob)
# @btime DE.solve(prob);

plt = Plots.plot(sol, idxs = [1], label = "v [mV]", xlabel="Time [ms]")