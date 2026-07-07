import OrdinaryDiffEq as DE
import Plots

using BenchmarkTools

ENV["QT_QPA_PLATFORM"] = "xcb"

struct GABAParameters{T<:AbstractFloat}
    c_m::T

    g_bar_Nag::T
    g_bar_Kg::T
    g_lg::T # this varies between GABA neurons by 0.05 + 0.05 (r - 0.5), where r ~ U(0, 1)

    E_Na::T
    E_K::T
    E_lg::T
end

const EPS = 1e-5


@inline function alpha_m(v)
    if abs(v + 30) > EPS
        return 0.1 * (v + 30) / (1 - exp(-(v + 30) / 10))
    else
        return 0.1 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_m(v) = 4 * exp(-(v + 55) / 18)

@inline alpha_h(v) = 0.01 * exp(-(v + 47) / 18)
@inline beta_h(v) = 1 / (1 + exp(-(v + 23) / 10))

@inline function alpha_n(v)
    if abs(v + 29) > EPS
        return 0.01 * (v + 29) / (1 - exp(-(v + 29) / 10))
    else
        return 0.01 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_n(v) = 0.0875 * exp(-(v + 39) / 80)


function gaba!(du, u, p::GABAParameters, t)

    v, n, h = u

    m = alpha_m(v) / (alpha_m(v) + beta_m(v))
    I_Na = p.g_bar_Nag * m * m * m * h * (p.E_Na - v)

    nsq = n * n
    I_K = p.g_bar_Kg * nsq * nsq * (p.E_K - v)

    I_l = p.g_lg * (p.E_lg - v)

    # external current
    I_add = 0.8

    #dv/dt
    du[1] = I_Na + I_K + I_l + I_add

    #dn/dt
    du[2] = alpha_n(v) * (1 - n) - beta_n(v) * n

    #dh/dt
    du[3] = alpha_h(v) * (1 - h) - beta_h(v) * h

end


const p = GABAParameters(
    1.0,
    
    22.0,
    7.0,
    0.05, #g_lg

    55.0,
    -90.0,
    -51.0
)

n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

# initial conditions for v taken from Matlab implementation of Morozova 2016
v_init = -40.0

u0 = [v_init, n_steady(v_init), h_steady(v_init)]
# tspan = (0, 5000)
tspan = (0, 1000)

prob = DE.ODEProblem(gaba!, u0, tspan, p)
sol = DE.solve(prob)
# @btime DE.solve(prob);

# print(sol)

plt = Plots.plot(sol, idxs = [1])
display(plt)