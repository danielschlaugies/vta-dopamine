import Plots
import DifferentialEquations as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

g_l = rand(Distributions.Uniform(0.13, 0.23), 100)
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = hcat((Random.randperm(50)[1:10] for _ in 1:100)...)
const DA_thresh = -40.0

function run(nu_glu::Float64, N_s::Float64; jitter = true)
    Tmax = 20_000.0

    rng = Random.Xoshiro(1234)

    spikes, glu_indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0; jitter, rng)
    spikes *= 1000.0 # convert to ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    j = Parameters.j_sigmoid.(cumulative_signal)

    p = Parameters.ModelParameters(
        100,  # N DA
        50, # N GABA
        g_l,
        g_lg,
        connections,
        j,
        0.0,
        Parameters.g_h(0.0),
        Parameters.g_GIRK(0.0),
        Parameters.g_AMPA_DA(0.0),
        Parameters.g_GABA(0.0)
    )

    u0 = SmallNetwork.get_initial_conditions(p)
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    dopamine_callback = CB.VectorContinuousCallback(Utils.da_spike_condition, Utils.release_dopamine!, p.N_DA; interp_points = 0, save_positions = (false, false))
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = [1, 2, 3, (4:103)..., (404:503)...], callback = dopamine_callback)

    xlim = (10_000, 12_000)

    # Glu spike plot
    glu_spike_plot = Plots.scatter(spikes, glu_indices, markersize=1.5, xlabel="Time (ms)", ylabel="Neuron index", title="Glu neuron spikes", size=(1500, 300), xlim=xlim, legend=false)

    # NMDA activation plot
    nmda_activation = sol[3, :]
    nmda_activation_plot = Plots.plot(sol.t, nmda_activation; xlabel="Time (ms)", ylabel="NMDA activation", title="NMDA activation", size=(1500, 300), xlim=xlim, legend=false)

    # AMPA activation plot
    ampa_activation = sol[1, :] .* sol[2, :] 
    ampa_activation_plot = Plots.plot(sol.t, ampa_activation; xlabel="Time (ms)", ylabel="AMPA activation", title="AMPA activation", size=(1500, 300), xlim=xlim, legend=false) 

    # DA neuron spike plot
    da_indices = []
    da_spike_times = []
    for i in 1:100
        v_da = sol[4 + i - 1, :]
        spike_times = Utils.spike_times(sol.t, v_da, DA_thresh)
        append!(da_indices, fill(i, length(spike_times)))
        append!(da_spike_times, spike_times)
    end
    da_spike_plot = Plots.scatter(da_spike_times, da_indices, markersize=1.5, xlabel="Time (ms)", ylabel="Neuron index", title="DA neuron spikes", size=(1500, 600), xlim=xlim, legend=false)

    # dopamine concentration plot
    dopamine_concentration = sum(sol[104:203, :], dims=1)' ./ 100.0
    dopamine_concentration_plot = Plots.plot(sol.t, dopamine_concentration; xlabel="Time (ms)", ylabel="Avg. dopamine concentration (uM)", title="Dopamine concentration", size=(1500, 300), xlim=xlim, legend=false)    

    plt = Plots.plot(
        glu_spike_plot,
        nmda_activation_plot,
        ampa_activation_plot,
        da_spike_plot,
        dopamine_concentration_plot;
        layout = (5, 1),
        size = (1500, 1800)
    )

    Plots.savefig(plt, joinpath(@__DIR__, "morozova_like_figure_12.png"))

    return plt, sol
end