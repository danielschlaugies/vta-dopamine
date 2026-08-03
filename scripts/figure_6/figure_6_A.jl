import Plots
import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions
import StatsBase

using VTADopamine

const DA_thresh = -40.0

function da_spike_condition(out, u, t, integrator)
    v = @view u[4:(4 + integrator.p.N_DA - 1)]
    # out .= v .- DA_thresh
    @inbounds for i in 1:integrator.p.N_DA
        # out[i] = -(v[i] - DA_thresh)
        out[i] = (v[i] - DA_thresh)
    end
end

function release_dopamine!(integrator, idx)
    dopamine = @view integrator.u[(4 + integrator.p.N_DA * 4) : (4 + integrator.p.N_DA * 5 - 1)]
    dopamine[idx .== 1] .+= Equations.DA.DA_max
end

function run_simulation(EtOH::Float64, Tmax::Float64)
    spikes, _ = Glu.glu_spikes(50, Tmax / 1000, 14.0, 0.14, 4.0, 5.0; jitter = false)
    spikes *= 1000
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    j = Parameters.j_sigmoid.(cumulative_signal)

    p = Parameters.ModelParameters(
        100,  # N DA
        50, # N GABA
        rand(Distributions.Uniform(0.13, 0.23), 100),
        0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5),
        hcat((Random.randperm(50)[1:10] for _ in 1:100)...),
        j,
        EtOH,
        Parameters.g_h(EtOH),
        Parameters.g_GIRK(EtOH),
        Parameters.g_AMPA_DA(EtOH),
        Parameters.g_GABA(EtOH)
    )

    u0 = SmallNetwork.get_initial_conditions(p)
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    dopamine_callback = CB.VectorContinuousCallback(da_spike_condition, release_dopamine!, p.N_DA)
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = (4 + p.N_DA * 4):(4 + p.N_DA * 5 - 1), callback = dopamine_callback)

    total_dopamine = sum(sol[1:p.N_DA, :], dims=1)
    mean_dopamine = StatsBase.mean(total_dopamine) / p.N_DA

    return mean_dopamine, sol
end

for e in 0.0:0.25:5.0
    mean_dopamine, sol = run_simulation(e, 60_000.0)
    println("EtOH: $e g/kg, Mean Dopamine: $mean_dopamine")
end