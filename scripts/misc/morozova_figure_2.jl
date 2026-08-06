import Plots
import DifferentialEquations as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = reshape(collect(1:10), 10, 1)
const DA_thresh = -40.0
const GABA_thresh = 0.0

function run(nu_glu::Float64, N_s::Float64; jitter = true)
    Tmax = 20_000.0

    rng = Random.Xoshiro(1234)

    spikes, glu_indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0; jitter, rng)
    spikes *= 1000.0 # convert to ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    j = Parameters.j_sigmoid.(cumulative_signal)

    p = Parameters.ModelParameters(
        1,  # N DA
        50, # N GABA
        [0.18], # g_l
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
    # 9:58 -> GABA voltages
    # 159:208 -> GABA activations
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = [1, 2, 3, 4, 8, 9:58..., 159:208...], callback = dopamine_callback)

    xlim = (10_000, 12_000)

    # Glu spike plot
    glu_spike_plot = Plots.scatter(spikes, glu_indices, markersize=1.5, xlabel="Time (ms)", ylabel="Neuron index", title="Glu neuron spikes", size=(1500, 300), xlim=xlim, legend=false)

    # GABA spikes plot
    gaba_spike_indices = []
    gaba_spike_times = []
    for i in 1:10
        v_gaba = sol[6 + i - 1, :]
        spike_times = Utils.spike_times(sol.t, v_gaba, GABA_thresh)
        append!(gaba_spike_indices, fill(i, length(spike_times)))
        append!(gaba_spike_times, spike_times)
    end
    gaba_spike_plot = Plots.scatter(gaba_spike_times, gaba_spike_indices, markersize=1.5, xlabel="Time (ms)", ylabel="Neuron index", title="GABA neuron spikes", size=(1500, 300), xlim=xlim, legend=false)

    # GABA gating
    gaba_gating = sum(sol[56:65, :], dims=1)' ./ 10.0
    gaba_gating_plot = Plots.plot(sol.t, gaba_gating; xlabel="Time (ms)", ylabel="GABA gating", title="GABA gating", size=(1500, 300), xlim=xlim, legend=false)

    # NMDA activation plot
    nmda_activation = sol[3, :]
    nmda_activation_plot = Plots.plot(sol.t, nmda_activation; xlabel="Time (ms)", ylabel="NMDA activation", title="NMDA activation", size=(1500, 300), xlim=xlim, legend=false)

    # AMPA activation plot
    ampa_activation = sol[1, :] .* sol[2, :] 
    ampa_activation_plot = Plots.plot(sol.t, ampa_activation; xlabel="Time (ms)", ylabel="AMPA activation", title="AMPA activation", size=(1500, 300), xlim=xlim, legend=false) 

    # DA neuron voltage plot
    da_voltage = sol[4, :]
    da_voltage_plot = Plots.plot(sol.t, da_voltage; xlabel="Time (ms)", ylabel="DA neuron voltage (mV)", title="DA neuron voltage", size=(1500, 300), xlim=xlim, legend=false)

    # dopamine concentration plot
    dopamine_concentration = sol[5, :]
    dopamine_concentration_plot = Plots.plot(sol.t, dopamine_concentration; xlabel="Time (ms)", ylabel="Dopamine concentration (uM)", title="Dopamine concentration", size=(1500, 300), xlim=xlim, legend=false)    

    plt = Plots.plot(
        glu_spike_plot,
        gaba_spike_plot,
        gaba_gating_plot,
        nmda_activation_plot,
        ampa_activation_plot,
        da_voltage_plot,
        dopamine_concentration_plot;
        layout = (7, 1),
        size = (1500, 2100)
    )

    Plots.savefig(plt, joinpath(@__DIR__, "morozova_like_figure_2.png"))

    return plt, sol
end