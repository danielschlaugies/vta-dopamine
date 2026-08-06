import OrdinaryDiffEq as DE
import DiffEqCallbacks as CB
import OrdinaryDiffEqLowOrderRK
import Random

Random.seed!(123)

ENV["QT_QPA_PLATFORM"] = "xcb"

# include("glu_spikes.jl")
# include("parameters.jl")
using VTADopamine

Tmax = 20_000.0 # maximum time in ms

N_s = 0.14
nu_glu = 20.0
spikes, indices = Glu.glu_spikes(50, Tmax / 1000.0, nu_glu, N_s, 4.0, 5.0; jitter = false)
spikes = spikes .* 1000.0

spike_bins = Glu.bin_spike_counts(spikes, Tmax)
# j_input = 1.0 ./ (1.0 .+ exp.(-(spike_bins .- 4.0) ./ 0.5))
j_input = Parameters.j_sigmoid.(spike_bins)

function synapses!(du, u, p, t)
    
    j_index = clamp(floor(Int, t) + 1, firstindex(spike_bins), lastindex(spike_bins))
    j = @inbounds j_input[j_index]

    s_act_AMPA = u[1]    
    s_des_AMPA = u[2]

    # s_act_NMDA
    s_act_NMDA = u[3]

    du[1], du[2] = Parameters.AMPA_activation_desensitization(j, s_act_AMPA, s_des_AMPA)
    du[3] = Parameters.NMDA_activation(j, s_act_NMDA)
    
end

u0 = [0.0, 1.0, 0.0]
tspan = (0.0, Tmax)

prob = DE.ODEProblem(synapses!, u0, tspan, ())


sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt=0.02)

import Plots

p1 = Plots.plot(sol.t, sol[1, :] .* sol[2, :], label = "p_AMPA")
p2 = Plots.plot(sol.t, sol[3, :], label = "p_NMDA")

p3 = Plots.plot(spike_bins, label = "cumulative signal", ylim=(0, 12))
p4 = Plots.plot(j_input, label = "j(Q(t))")

pp = Plots.plot(p1, p3, p2, p4; layout = (2, 2), link=:x, plot_title="synchrony: $N_s, glu rate: $nu_glu Hz", xlabel="Time [ms]", xlim=(8_000, 9_000))

Plots.savefig(pp, joinpath(@__DIR__, "synaptic_activation.svg"))