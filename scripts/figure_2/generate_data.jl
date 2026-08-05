using CSV
using DataFrames
using Base.Threads
using ArgParse

import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import Random
import Distributions
import Dates

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

const SEED_VALUE = 1234
Random.seed!(SEED_VALUE)

const g_l = 0.18
const gaba_leak_conductances = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), 50) .- 0.5)
const DA_thresh = -40.0


function run_simulation(nu_glu::Float64, N_s::Float64, Tmax::Float64; jitter::Bool = false, rng::Random.AbstractRNG = Random.default_rng())

    ### GENERATE GLU INPUT
    spikes, _ = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0; jitter = jitter, rng)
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
        0.0, # EtOH
        Parameters.g_h(0.0),
        Parameters.g_GIRK(0.0),
        Parameters.g_AMPA_DA(0.0),
        Parameters.g_GABA(0.0)
    )

    u0 = SmallNetwork.get_initial_conditions(p)

    ### solve ODE
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, save_idxs = [4], saveat = 0.1)

    ### analyse solution
    freq = Utils.average_spike_frequency(sol.t / 1000.0, sol[1, :], DA_thresh)
    da_spikes = Utils.spike_times(sol.t, sol[1, :], -40.0)

    return sol, freq, Utils.cv_isi(da_spikes), Utils.spikes_within_bursts(da_spikes)
end

function run_parameter_combination(nu_glu::Float64, N_s::Float64, Tmax::Float64, jitter::Bool = false)
    rng = Random.Xoshiro(SEED_VALUE)

    started = time_ns()

    try
        _, rate, cv_isi, swb = run_simulation(nu_glu, N_s, Tmax; jitter, rng)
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


### from command line call by 
# julia --project=. --threads 8 scripts/figure_2/generate_data.jl 

function (@main)(args)
    parser = ArgParseSettings()
    @add_arg_table parser begin
        "--time", "-t"
            help = "Simulation time in milliseconds"
            arg_type = Float64
            default = 20_000.0
        "--file", "-f"
            help = "Output CSV file name"
            arg_type = String
            default = "data.csv"
        "--dense", "-d"
            help = "sample dense grid of parameters instead of sparse grid"
            arg_type = Bool
            default = false
        "--jitter", "-j"
            help = "add jitter to GLU spike times"
            arg_type = Bool
            default = false
    end

    args = parse_args(parser)

    Random.seed!(SEED_VALUE)

    if args["dense"]
        glu_rates = 2.0:2.0:74.0 # 37 points
        synchronies = 0.00:0.02:0.30 # 16 points
    else
        glu_rates = 5.0:10.0:75.0 # 8 points
        synchronies = 0.02:0.04:0.30 # 8 points
    end

    combinations = collect(Iterators.product(glu_rates, synchronies))
    println("Running $(length(combinations)) combinations of parameters")
    println("Simulation time: $(args["time"]) ms")
    println("Available Julia threads: $(Threads.nthreads())")

    println("started at $(Dates.now())")
    start_time = time()

    tasks = map(combinations) do combination
        nu_glu, n_s = combination
        Threads.@spawn run_parameter_combination(nu_glu, n_s, args["time"], args["jitter"])
    end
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

    CSV.write(args["file"], results)
    println("written results to $(args["file"])")

    end_time = time()
    println("finished at $(Dates.now())")
    println("simulation took $((end_time - start_time) / 60.0) minutes")

end

# main(ARGS)
