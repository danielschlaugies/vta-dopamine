import OrdinaryDiffEq as DE
import DiffEqCallbacks as CB

ENV["QT_QPA_PLATFORM"] = "xcb"

include("glu_spikes.jl")
include("parameters.jl")

Tmax = 9000.0 # maximum time in ms

spikes, indices = Glu.glu_spikes(50, Tmax / 1000.0, 4.0, 0.00, 4.0, 5.0)
spikes = spikes .* 1000.0

# for _ in 1:7
#     push!(spikes, 2000.0)
# end

sort!(spikes)

function Q(t)
    low_idx = searchsortedfirst(spikes, t - 1.0)
    high_idx = searchsortedlast(spikes, t)

    return Float64(high_idx - low_idx + 1)
end

function synapses!(du, u, p, t)
    du[1] = 0.0 # Q(t)
    
    j = 1.0 / (1.0 + exp(-(Q(t) - 9.0) / 1.3))


    # s_act_AMPA
    s_act_AMPA = u[2]
    du[2] = j * (1.0 - s_act_AMPA) / Parameters.tau_act - (1.0 - j) * s_act_AMPA / Parameters.tau_deact

    # s_des_AMPA
    s_des_AMPA = u[3]
    du[3] = (1.0 - j) * (1.0 - s_des_AMPA) / Parameters.tau_desrel - j * s_des_AMPA / Parameters.tau_des

    # s_act_NMDA
    s_act_NMDA = u[4]
    du[4] = j * (1.0 - s_act_NMDA) / Parameters.tau_nact - (1.0 - j) * s_act_NMDA / Parameters.tau_ndeact
end

u0 = [0.0, 0.0, 1.0, 0.0]
tspan = (0.0, Tmax)


tstops = vcat(spikes, spikes .+ 1.0)
tstops = sort(unique(tstops))
tstops = filter(t -> 0.0 < t < Tmax, tstops)

prob = DE.ODEProblem(synapses!, u0, tspan, ())
sol = DE.solve(prob, tstops = tstops)

import Plots

uu = reduce(hcat, sol.u)'

p1 = Plots.plot(sol.t, uu[:, 2] .* uu[:, 3], label = "p_AMPA")
p2 = Plots.plot(sol.t, uu[:, 4], label = "p_NMDA")

pp = Plots.plot(p1, p2; layout = (2, 1), link=:x)
