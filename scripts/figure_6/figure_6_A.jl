import Plots
import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB
import Random
import Distributions
import StatsBase
import CSV
import DataFrames

using Base.Threads
using LaTeXStrings

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

const DA_thresh = -40.0
# g_l = [0.18, rand(Distributions.Uniform(0.13, 0.23), 99)...]
g_l = rand(Distributions.Uniform(0.13, 0.23), 100)
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = hcat((Random.randperm(50)[1:10] for _ in 1:100)...)

normalized_sigmoid_1(x, P_0, P_M) = P_0 + (P_M - P_0) / (1.0 + exp(-(x - 1.2) / 0.3))
normalized_sigmoid_2(x, P_0, P_M) = P_0 + (P_M - P_0) / (1.0 + exp(-(x - 2.4) / 0.3))

function da_spike_condition(out, u, t, integrator)
    v = @view u[4:(4 + integrator.p.N_DA - 1)]
    @inbounds for i in 1:integrator.p.N_DA
        out[i] = (v[i] - DA_thresh)
    end
end

function release_dopamine!(integrator, idx)
    dopamine = @view integrator.u[(4 + integrator.p.N_DA * 4) : (4 + integrator.p.N_DA * 5 - 1)]
    for i in eachindex(idx)
        if idx[i] == 1
            dopamine[i] += Equations.DA.DA_max
        end
    end
end

function run_simulation(EtOH::Float64, Tmax::Float64, j::Vector{Float64})

    p = Parameters.ModelParameters(
        100,  # N DA
        50, # N GABA
        g_l,
        g_lg,
        connections,
        j,
        EtOH,
        Parameters.g_h(EtOH),
        Parameters.g_GIRK(EtOH),
        Parameters.g_AMPA_DA(EtOH),
        Parameters.g_GABA(EtOH)
    )

    u0 = SmallNetwork.get_initial_conditions(p)
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    dopamine_callback = CB.VectorContinuousCallback(da_spike_condition, release_dopamine!, p.N_DA; interp_points = 0, save_positions = (false, false))
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = (4 + p.N_DA * 4):(4 + p.N_DA * 5 - 1), callback = dopamine_callback)

    total_dopamine = sum(sol[1:p.N_DA, :], dims=1)
    mean_dopamine = StatsBase.mean(total_dopamine) / p.N_DA

    return mean_dopamine, sol
end

function plot()

    rng = Random.Xoshiro(1234)
    spikes, _ = Glu.glu_spikes(50, 60_000.0 / 1000, 14.0, 0.14, 4.0, 5.0; jitter = true, rng=rng)
    spikes *= 1000
    cumulative_signal = Glu.bin_spike_counts(spikes, 60_000.0)
    j = Parameters.j_sigmoid.(cumulative_signal)

    EtOH_values = collect(0.0:0.1:4.0)
    DA_values = zeros(length(EtOH_values)) 
    Threads.@threads for (i, e) in collect(enumerate(EtOH_values))
        mean_dopamine, sol = run_simulation(e, 60_000.0, j)
        DA_values[i] = mean_dopamine
        println("EtOH: $e g/kg, Mean Dopamine: $mean_dopamine")
    end

    plt = Plots.plot(
        EtOH_values, DA_values;
        xlabel="EtOH concentration (g/kg)",
        ylabel=latexstring("Mean Dopamine ",  L"(\mu \textrm{M})"),
        linewidth=2,
        legend=false
    )
    Plots.savefig(plt, joinpath(@__DIR__, "figure_6_A.svg"))
    return plt
end

function plot_with_shifted_sigmoid()
    rng = Random.Xoshiro(1234)
    spikes, _ = Glu.glu_spikes(50, 60_000.0 / 1000, 14.0, 0.28, 4.0, 5.0; jitter = true, rng=rng)
    spikes *= 1000
    cumulative_signal = Glu.bin_spike_counts(spikes, 60_000.0)
    j = Parameters.j_sigmoid.(cumulative_signal)

    EtOH_values = collect(0.0:0.1:4.0)
    DA_values = zeros(length(EtOH_values)) 
    Threads.@threads for (i, e) in collect(enumerate(EtOH_values))
        p = Parameters.ModelParameters(
            100,  # N DA
            50, # N GABA
            g_l,
            g_lg,
            connections,
            j,
            e,
            normalized_sigmoid_1(e, Parameters.P_0_g_h, Parameters.P_M_g_h),
            normalized_sigmoid_1(e, Parameters.P_0_g_GIRK, Parameters.P_M_g_GIRK),
            normalized_sigmoid_1(e, Parameters.P_0_g_AMPA_DA, Parameters.P_M_g_AMPA_DA),
            normalized_sigmoid_2(e, Parameters.P_0_g_GABA, Parameters.P_M_g_GABA)
        )

        u0 = SmallNetwork.get_initial_conditions(p)
        prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, 60_000.0), p)
        dopamine_callback = CB.VectorContinuousCallback(da_spike_condition, release_dopamine!, p.N_DA)
        sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = (4 + p.N_DA * 4):(4 + p.N_DA * 5 - 1), callback = dopamine_callback)

        total_dopamine = sum(sol[1:p.N_DA, :], dims=1)
        mean_dopamine = StatsBase.mean(total_dopamine) / p.N_DA
        DA_values[i] = mean_dopamine
        println("EtOH: $e g/kg, Mean Dopamine: $mean_dopamine")
    end

    df = DataFrames.DataFrame(EtOH=EtOH_values, MeanDopamine=DA_values)
    CSV.write(joinpath(@__DIR__, "figure_6_A_data.csv"), df)

    plt = Plots.plot(
        EtOH_values, DA_values;
        xlabel="EtOH concentration (g/kg)",
        ylabel=latexstring("Mean Dopamine ",  L"(\mu \textrm{M})"),
        title= "figure 6, shifted sigmoids",
        linewidth=2,
        legend=false
    )
    Plots.savefig(plt, joinpath(@__DIR__, "figure_6_A_sigmoid_shifted.png"))
    return plt
end

function plot_6_D_and_E()

    rng = Random.Xoshiro(1234)
    spikes, _ = Glu.glu_spikes(50, 30_000.0 / 1000, 14.0, 0.14, 4.0, 5.0; jitter = true, rng=rng)
    spikes *= 1000
    cumulative_signal = Glu.bin_spike_counts(spikes, 30_000.0)
    j = Parameters.j_sigmoid.(cumulative_signal)


    plots_D = []
    plots_E = []
    for EtOH in [0.0, 2.0, 3.0]
        p = Parameters.ModelParameters(
        100,  # N DA
        50, # N GABA
        g_l,
        g_lg,
        connections,
        j,
        EtOH,
        # Parameters.g_h(EtOH),
        Parameters.denormalized_g_h(EtOH),
        # Parameters.g_GIRK(EtOH),
        Parameters.denormalized_g_GIRK(EtOH),
        # Parameters.g_AMPA_DA(EtOH),
        Parameters.denormalized_g_AMPA_DA(EtOH),
        # Parameters.g_GABA(EtOH)
        Parameters.denormalized_g_GABA(EtOH),
        )

        u0 = SmallNetwork.get_initial_conditions(p)
        prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, 30_000.0), p)
        dopamine_callback = CB.VectorContinuousCallback(da_spike_condition, release_dopamine!, p.N_DA)
        sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02,
            saveat = 0.1,   
            save_idxs = [4:(4 + p.N_DA - 1)..., (4 + 4*p.N_DA):(4 + 5*p.N_DA + p.N_GABA - 1)...],
            callback = dopamine_callback
        )

        # figure D
        avg_dopamine = (sum(sol[(p.N_DA + 1):(2*p.N_DA), :], dims=1))' / p.N_DA
        figure_D = Plots.plot(sol.t, avg_dopamine, xlabel = "Time (s)", ylabel = "avg dopamine (mu M)", label = "EtOH: $EtOH g/kg", linewidth = 0.5, xlim=(10_000, 30_000), xticks=([10_000, 20_000, 30_000], ["10", "20", "30"]), legend=:topright)
        push!(plots_D, figure_D)

        # figure E
        spike_indices = []
        spike_times = []
        for i in 1:40
            spike_times_i = Utils.spike_times(sol.t, sol[4 + i - 1, :], DA_thresh)
            push!(spike_times, spike_times_i)
            push!(spike_indices, fill(i, length(spike_times_i)))    
        end
        figure_E = Plots.scatter(spike_times, spike_indices,
            title = "EtOH: $EtOH g/kg",
            xlabel = "Time (s)",
            ylabel = "DA unit",
            xlim=(24_000, 26_000),
            xticks=([24_000, 25_000, 26_000], ["24", "25", "26"]),
            mc=:white,
            ms = 3,
            legend = false
        )
        push!(plots_E, figure_E)
    end

    D = Plots.plot(plots_D..., layout = (length(plots_D), 1), size = (1000, 1200))
    E = Plots.plot(plots_E..., layout = (length(plots_E), 1), size = (1000, 1200))
    Plots.savefig(D, joinpath(@__DIR__, "figure_6_D.svg"))
    Plots.savefig(E, joinpath(@__DIR__, "figure_6_E.svg"))

    return D, E
end