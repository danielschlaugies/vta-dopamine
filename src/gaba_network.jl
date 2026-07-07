import OrdinaryDiffEq as DE
import Distributions
import Plots

using BenchmarkTools

ENV["QT_QPA_PLATFORM"] = "xcb"

struct GABANetworkParameters
    N::Int64
    c_m::Float64

    g_bar_Nag::Float64
    g_bar_Kg::Float64
    g_lg::Vector{Float64} # this varies between GABA neurons by 0.05 + 0.05 (r - 0.5), where r ~ U(0, 1), g_lg is an array of length N
    g_el::Float64

    E_Na::Float64
    E_K::Float64
    E_lg::Float64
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


function gaba!(du, u, p::GABANetworkParameters, t)

    v = @view u[:, 1]
    n = @view u[:, 2]
    h = @view u[:, 3]
    # v, n, h = u

    # m = alpha_m.(v) ./ (alpha_m.(v) .+ beta_m.(v))
    # I_Na = p.g_bar_Nag .* m .* m .* m .* h .* (p.E_Na .- v)

    # nsq = n .* n
    # I_K = p.g_bar_Kg .* nsq .* nsq .* (p.E_K .- v)

    # I_l = p.g_lg .* (p.E_lg .- v)

    # external current
    I_add = 1.1

    v_average = sum(v) ./ p.N

    #dv/dt
    dv = @view du[:, 1]
    # @. dv = p.g_bar_Nag * (alpha_m(v) / (alpha_m(v) + beta_m(v)))^3 * h *(p.E_Na - v) +
    #     (p.g_bar_Kg * n^4 * (p.E_K - v)) +
    #     (p.g_lg * (p.E_lg - v)) +
    #     #TODO: not sure about sign in electrical coupling
    #     (p.g_el * (v_average - v)) +
    #     I_add

    # dv .= I_Na .+ I_K .+ I_l .+ I_add

    #dn/dt
    dn = @view du[:, 2]
    # dn .= alpha_n.(v) .* (1 .- n) .- beta_n.(v) .* n

    #dh/dt
    dh = @view du[:, 3]
    # dh .= alpha_h.(v) .* (1 .- h) .- beta_h.(v) .* h

    @inbounds for i in 1:p.N
        vi = v[i]
        ni = n[i]
        hi = h[i]

        am = alpha_m(vi)
        m_inf = am / (am + beta_m(vi))

        dv[i] = p.g_bar_Nag * (m_inf)^3 * hi * (p.E_Na - vi) +
            (p.g_bar_Kg * (ni)^4 * (p.E_K - vi)) + 
            (p.g_el * (v_average -vi)) + 
            I_add

        dn[i] = alpha_n(vi) * (1 - ni) - beta_n(vi) * ni

        dh[i] = alpha_h(vi) * (1 - hi) - beta_h(vi) * hi

    end
    

end

const N = 100  # number of neurons

const p = GABANetworkParameters(
    N,

    1.0,
    
    22.0,
    7.0,

    0.05 .+ 0.05 .* (rand(Distributions.Uniform(), N) .- 0.5), #g_lg
    0.02,

    55.0,
    -90.0,
    -51.0
)

n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

# initial conditions for v taken from Matlab implementation of Morozova 2016
v_init = -40.0

u0 = zeros(p.N, 3)
u0[:, 1] .= v_init .+ rand(Distributions.Uniform(-20, 20), N)
# u0[1, :] = [-40.0, 20.0]
u0[:, 2] .= n_steady.(u0[:, 1])
u0[:, 3] .= h_steady.(u0[:, 1])
# tspan = (0, 5000)
tspan = (0, 1000)

prob = DE.ODEProblem(gaba!, u0, tspan, p)
sol = DE.solve(prob)
# @btime DE.solve(prob);

# print(sol)

plt = Plots.plot(sol, idxs = [1, 4, 7])
display(plt)