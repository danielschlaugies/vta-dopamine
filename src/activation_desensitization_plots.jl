import OrdinaryDiffEq as DE
import DiffEqCallbacks as CB
import OrdinaryDiffEqLowOrderRK

ENV["QT_QPA_PLATFORM"] = "xcb"

include("glu_spikes.jl")
include("parameters.jl")

Tmax = 20_000.0 # maximum time in ms

N_s = 0.10
nu_glu = 30.0
spikes, indices = Glu.glu_spikes(50, Tmax / 1000.0, nu_glu, N_s, 4.0, 5.0)
spikes = spikes .* 1000.0

spike_bins = Glu.bin_spike_counts(spikes, Tmax)


sort!(spikes)

@inline j_function(x) = 1.0 / (1.0 + exp(-(x - 9.0) / 1.3))   

function synapses!(du, u, p, t)
    du[1] = 0.0 # Q(t)
    
    j = j_function(u[1])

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

function update_glu_count!(integrator)
    bin = clamp(floor(Int, integrator.t) + 1, firstindex(spike_bins), lastindex(spike_bins))
    integrator.u[1] = spike_bins[bin]
end

u0 = [0.0, 0.0, 1.0, 0.0]
tspan = (0.0, Tmax)

prob = DE.ODEProblem(synapses!, u0, tspan, ())

spike_callback = CB.PresetTimeCallback(1.0:Tmax, update_glu_count!)

sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt=0.02, callback = spike_callback)

import Plots


p1 = Plots.plot(sol.t, sol[2, :] .* sol[3, :], label = "p_AMPA")
p2 = Plots.plot(sol.t, sol[4, :], label = "p_NMDA")

p3 = Plots.plot(sol.t, sol[1, :], label = "cumulative signal")
p4 = Plots.plot(sol.t, j_function.(sol[1, :]), label = "j(Q(t))")

pp = Plots.plot(p1, p3, p2, p4; layout = (2, 2), link=:x, plot_title="N_s: $N_s, nu_glu: $nu_glu Hz", xlabel="Time [ms]", xlim=(500, 1000))
