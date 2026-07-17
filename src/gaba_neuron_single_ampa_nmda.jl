import OrdinaryDiffEq as DE
import Plots

include("parameters.jl")


ENV["QT_QPA_PLATFORM"] = "xcb"

const EPS = 1e-5


@inline function alpha_m(v)
    if abs(v + 30) > EPS
        return 0.1 * (v + 30) / (1 - exp(-(v + 30) / 10))
    else
        return 0.1 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_m(v) = 4 * exp(-(v + 55) / 18)

# TODO: alpha_h does not seem to work as reported in the appendix
# @inline alpha_h(v) = 0.01 * exp(-(v + 47) / 18)
@inline alpha_h(v) = 0.07 * exp(-(v + 53) / 20)
@inline beta_h(v) = 1 / (1 + exp(-(v + 23) / 10))

@inline function alpha_n(v)
    if abs(v + 29) > EPS
        return 0.01 * (v + 29) / (1 - exp(-(v + 29) / 10))
    else
        return 0.01 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_n(v) = 0.0875 * exp(-(v + 39) / 80)


function gaba!(du, u, p, t)

    v, n, h = u

    m = alpha_m(v) / (alpha_m(v) + beta_m(v))

    g_lg = 0.025

    g_NMDA = Parameters.g_bar_NMDA_GABA / (1.0 + 0.1 * 1.4 * exp(-0.062 * v))

    #dv/dt
    du[1] = Parameters.g_bar_Nag * m^3 * h * (Parameters.E_Na - v) +    # I_Na
        Parameters.g_bar_Kg * n^4 * (Parameters.E_K - v) +              # I_K
        g_lg * (Parameters.E_lg - v)                                    # I_leak


    if t >= 500.0
        du[1] +=  g_NMDA * 0.03 * (Parameters.E_AMPA - v) +            # I_NMDA
            Parameters.g_bar_AMPA_GABA * 0.0018 * (Parameters.E_AMPA - v)

    end


    #dn/dt
    du[2] = alpha_n(v) * (1 - n) - beta_n(v) * n

    #dh/dt
    du[3] = alpha_h(v) * (1 - h) - beta_h(v) * h

end


n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

# initial conditions for v taken from Matlab implementation of Morozova 2016
v_init = -40.0

u0 = [v_init, n_steady(v_init), h_steady(v_init)]
tspan = (0, 1000)

prob = DE.ODEProblem(gaba!, u0, tspan, ())
sol = DE.solve(prob)


plt = Plots.plot(sol, idxs = [1], xlabel = "Time [ms]", label = "V [mV]")