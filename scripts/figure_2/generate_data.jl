using CSV
using DataFrames
using Base.Threads

import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import Random
import Distributions
import Dates

using VTADopamine


const SEED_VALUE = 1234
Random.seed!(SEED_VALUE)

const g_l = 0.18
const gaba_leak_conductances = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
const Tmax = 200_000.0 # simulation time in ms
const DA_thresh = -40.0


function run_simulation(nu_glu::Float64, N_s::Float64, rng::Random.AbstractRNG)

    ### GENERATE GLU INPUT
    spikes, _ = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0; jitter = false, rng)
    # convert spike times to ms
    spikes *= 1000
    # cumulative_signal[i] = number of spikes between [i -1, i) where i an integer and represents time in ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    # the"nonlinear summation"
    j = Parameters.j_sigmoid.(cumulative_signal)

    ### SETUP MODEL STRUCT
    p = Parameters.ModelParameters(
        1,  # N DA
        50, # N GABA
        [g_l],
        gaba_leak_conductances,
        reshape(collect(1:10), 10, 1),
        j,
        0.0
    )

    u0 = SmallNetwork.get_initial_conditions(p)

    ### solve ODE
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, save_idxs = [4], saveat = 0.1)

    ### analyse solution
    freq = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], DA_thresh)
    da_spikes = Utils.spike_times(sol.t, sol[1, :], -40.0)

    return freq, Utils.cv_isi(da_spikes), Utils.spikes_within_bursts(da_spikes)
end

function run_parameter_combination(nu_glu::Float64, N_s::Float64)
    rng = Random.Xoshiro(SEED_VALUE)

    started = time_ns()

    try
        rate, cv_isi, swb = run_simulation(nu_glu, N_s, rng)
        return (
            nu_glu = nu_glu,
            N_s = N_s,
            rate = rate,
            cv_isi = cv_isi,
            swb = swb,
            elapsed_seconds = (time_ns() - started) / 1e9,
            status = "ok",
            error = "",
        )
    catch err
        return (
            nu_glu = nu_glu,
            N_s = N_s,
            rate = missing,
            cv_isi = missing,
            swb = missing,
            elapsed_seconds = (time_ns() - started) / 1e9,
            status = "error",
            error = sprint(showerror, err),
        ) 
    end
end

const glu_rates = 5.0:5.0:75.0 
# const glu_rates = 2.5:2.5:60.0 
const synchronies = 0.02:0.02:0.30
# const synchronies = 0.00:0.02:0.20


combinations = collect(Iterators.product(glu_rates, synchronies))

println("Running $(length(combinations)) combinations of parameters")
println("Available Julia threads: $(Threads.nthreads())")

println("started at $(Dates.now())")
start_time = time()

tasks = map(combinations) do combination
    nu_glu, n_s = combination
    Threads.@spawn run_parameter_combination(nu_glu, n_s)
end

# `combinations` (and therefore `tasks`) is a matrix because it comes from
# `Iterators.product`. DataFrame columns must be vectors, so flatten the grid.
rows = vec(fetch.(tasks))

results = DataFrame(
    glu_rate = [row.nu_glu for row in rows],
    synchrony = [row.N_s for row in rows],
    rate = [row.rate for row in rows],
    cv_isi = [row.cv_isi for row in rows],
    swb = [row.swb for row in rows],
    elapsed_seconds = [row.elapsed_seconds for row in rows],
    status = [row.status for row in rows],
    error = [row.error for row in rows],
)

CSV.write(joinpath(@__DIR__, "data.csv"), results)
println("written results to data.csv")

end_time = time()
println("finished at $(Dates.now())")
println("simulation took $((end_time - start_time) / 60.0) minutes")