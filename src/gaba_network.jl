import OrdinaryDiffEq as DE
import Distributions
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

const N = 50  # number of neurons

function gaba!(du, u, p, t)

    v = @view u[:, 1]
    n = @view u[:, 2]
    h = @view u[:, 3]
    GABA = @view u[:, 4]

    v_total = sum(v)

    #dv/dt
    dv = @view du[:, 1]
    #dn/dt
    dn = @view du[:, 2]
    #dh/dt
    dh = @view du[:, 3]
    #dGABA/dt
    dGABA = @view du[:, 4]


    @inbounds for i in 1:N
        vi = v[i]
        ni = n[i]
        hi = h[i]
        GABA_i = GABA[i]

        am = alpha_m(vi)
        m_inf = am / (am + beta_m(vi))

        g_lg_i = p[i]

        dv[i] = Parameters.g_bar_Nag * (m_inf)^3 * hi * (Parameters.E_Na - vi) +
            (Parameters.g_bar_Kg * (ni)^4 * (Parameters.E_K - vi)) + 
            (g_lg_i * (Parameters.E_lg - vi)) + 
            # TODO: double check which version was intended, with first one neurons are almost perfectly synchronised
            # (Parameters.g_el * (v_total - N * vi)) 
            (Parameters.g_el * (v_total / N - vi)) 

        dn[i] = alpha_n(vi) * (1 - ni) - beta_n(vi) * ni

        dh[i] = alpha_h(vi) * (1 - hi) - beta_h(vi) * hi

        g_spike = 1.0 / (1.0 + exp(-vi / 2.0))
        dGABA[i] = g_spike * (1.0 - GABA_i) / Parameters.tau_gact - (1.0 - g_spike) * GABA_i / Parameters.tau_gdeact

    end

end


n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

# initial conditions for v taken from Matlab implementation of Morozova 2016
u0 = zeros(N, 4)
u0[:, 1] .= rand(Distributions.Uniform(-90.0, -60.0), N)
u0[:, 2] .= n_steady.(u0[:, 1])
u0[:, 3] .= h_steady.(u0[:, 1])
tspan = (0, 500)

g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), N) .- 0.5)

prob = DE.ODEProblem(gaba!, u0, tspan, g_lg)
sol = DE.solve(prob)

p1 = Plots.plot(sol, vars=(0, 1), label = "V_1 [mV]", xlabel = "Time [ms]")
p2 = Plots.plot(sol, vars=(0, 2), label = "V_2 [mV]", xlabel = "Time [ms]")
p3 = Plots.plot(sol, vars=(0, 3), label = "V_3 [mV]", xlabel = "Time [ms]")

plt = Plots.plot(p1, p2, p3, layout = (3, 1), link=:x)