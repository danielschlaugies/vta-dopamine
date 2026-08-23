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
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

Random.seed!(1234)

const DA_thresh = -40.0
g_l = rand(Distributions.Uniform(0.13, 0.23), 100)
g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
connections = hcat((Random.randperm(50)[1:10] for _ in 1:100)...)

function gen_avg_da_data()

    rng = Random.Xoshiro(1234)
    spikes, _ = Glu.glu_spikes(50, 60_000.0 / 1000, 14.0, 0.14, 4.0, 5.0; jitter = true, rng=rng)   
    spikes *= 1000
    cumulative_signal = Glu.bin_spike_counts(spikes, 60_000.0)
    j = Parameters.j_sigmoid.(cumulative_signal)

    EtOH_values = collect(0.0:0.1:4.0)
    avg_da_freqs = zeros(length(EtOH_values))
    Threads.@threads for (i, e) in collect(enumerate(EtOH_values))
        p = Parameters.ModelParameters(
            100,  # N DA
            50, # N GABA
            g_l,
            g_lg,
            connections,
            j,
            e,
            Parameters.denormalized_g_h(e),
            Parameters.denormalized_g_GIRK(e),
            Parameters.denormalized_g_AMPA_DA(e),
            Parameters.denormalized_g_GABA(e)
        )

        u0 = SmallNetwork.get_initial_conditions(p)
        prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, 60_000.0), p)
        sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1, save_idxs = (4):(4 + p.N_DA - 1))

        avg_da_freq = 0
        for j in 1:p.N_DA
            avg_da_freq += Utils.average_spike_frequency(sol.t / 1000.0, sol[j, :], DA_thresh)
        end
        avg_da_freqs[i] = avg_da_freq / p.N_DA
        println("EtOH: $e, avg DA freq: $(avg_da_freqs[i])")
    end

    results = DataFrames.DataFrame(EtOH = EtOH_values, avg_da_freq = avg_da_freqs)
    CSV.write("etoh_avg_da_freqs.csv", results)
end

function plot()
    df = CSV.read("etoh_avg_da_freqs.csv", DataFrames.DataFrame)
    plt_freq = Plots.plot(df.EtOH, df.avg_da_freq, xlabel = "EtOH concentration (g/kg)", ylabel = "Average DA frequency (Hz)") 

    DA = @. (df.avg_da_freq * 0.1 * 0.2) / (4.0 - df.avg_da_freq * 0.1)
    plt_dopamine = Plots.plot(df.EtOH, DA, xlabel = "EtOH concentration (g/kg)", ylabel = "Average DA (mu M)")
    return plt_dopamine
end