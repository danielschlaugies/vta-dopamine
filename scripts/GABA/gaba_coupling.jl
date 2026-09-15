import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import Distributions
import Random
import Plots
import StatsBase
import Statistics

using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

Random.seed!(1234)

const N = 50  # number of GABA neurons
const GABA_THRESHOLD = 0.0
const g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), N) .- 0.5)

function gaba_common!(du, u, p, t)

    v = @view u[:, 1]
    n = @view u[:, 2]
    h = @view u[:, 3]
    GABA = @view u[:, 4]

    #dv/dt
    dv = @view du[:, 1]
    #dn/dt
    dn = @view du[:, 2]
    #dh/dt
    dh = @view du[:, 3]
    #dGABA/dt
    dGABA = @view du[:, 4]

    @inbounds for i in 1:N
        vi = v[i]
        ni = n[i]
        hi = h[i]
        GABA_i = GABA[i]

        mi = Equations.GABA.m_inf(vi)

        g_lg_i = p[i]

        dv[i] = Parameters.g_bar_Nag * (mi)^3 * hi * (Parameters.E_Na - vi) + # I_na
            (Parameters.g_bar_Kg * (ni)^4 * (Parameters.E_K - vi)) +    # I_k
            (g_lg_i * (Parameters.E_lg - vi))    # I_leak 

        dn[i], dh[i] = Equations.GABA.gating_derivatives(vi, ni, hi)

        dGABA[i] = Parameters.GABA_gating_differential(vi, GABA_i)
    end

end

function gaba_avg_coupling!(du, u, p, t)
    gaba_common!(du, u, p, t)

    v = @view u[:, 1]
    v_total = sum(v)

    dv = @view du[:, 1]
    @inbounds for i in 1:N
        vi = v[i]
        dv[i] += Parameters.g_el * (v_total / N - vi) 
    end
end

function gaba_pairwise_coupling!(du, u, p, t)
    gaba_common!(du, u, p, t)

    v = @view u[:, 1]
    v_total = sum(v)

    dv = @view du[:, 1]
    @inbounds for i in 1:N
        vi = v[i]
        dv[i] += Parameters.g_el * (v_total - N * vi)
    end
end

const Tmax = 20_000.0

u0 = zeros(N, 4)
u0[:, 1] .= -60.0
u0[:, 2] .= Equations.GABA.n_inf.(u0[:, 1])
u0[:, 3] .= Equations.GABA.h_inf.(u0[:, 1])

xlims = (10_000, 11_000)

prob_no_coupling = DE.ODEProblem(gaba_common!, u0, (0.0, Tmax), g_lg)
prob_avg_coupling = DE.ODEProblem(gaba_avg_coupling!, u0, (0.0, Tmax), g_lg)

scatter_style = (
    mc=:white,
    ms = 2,
    ma = 0.75,
)

sol_no_coupling = DE.solve(prob_no_coupling, OrdinaryDiffEqLowOrderRK.Euler(), dt=0.02, saveat=0.1, save_idxs = 1:N)
no_coupling_std = Statistics.std(sol_no_coupling, dims = 1)'
no_coupling_std_plot = Plots.plot(sol_no_coupling.t, no_coupling_std, label = "no coupling", xlabel = "Time (ms)", ylabel = "std(v) (mV)", title = "GABA Neurons: std(v) over time", xlim=xlims)
scatter_no_coupling = Plots.plot(title = "no coupling", xlabel = "Time (ms)", ylabel = "GABA neuron", xlim=xlims, grid=false, framestyle =:box)

for i in 1:N
    spikes_i = Utils.spike_times(sol_no_coupling.t, sol_no_coupling[i, :], GABA_THRESHOLD)
    Plots.scatter!(scatter_no_coupling, spikes_i, fill(i, length(spikes_i)); label=false, xlim=xlims, scatter_style...)
end

sol_avg_coupling = DE.solve(prob_avg_coupling, OrdinaryDiffEqLowOrderRK.Euler(), dt=0.02, saveat=0.1, save_idxs = 1:N)
avg_coupling_std = Statistics.std(sol_avg_coupling, dims = 1)'
avg_coupling_std_plot = Plots.plot(sol_avg_coupling.t, avg_coupling_std, label = "average coupling", xlabel = "Time (ms)", ylabel = "std(v) (mV)", title = "GABA Neurons: std(v) over time", xlim=xlims)
scatter_avg_coupling = Plots.plot(title = "electrical coupling", xlabel = "Time (ms)", xlim=xlims, grid=false, framestyle =:box)
for i in 1:N
    spikes_i = Utils.spike_times(sol_avg_coupling.t, sol_avg_coupling[i, :], GABA_THRESHOLD)
    Plots.scatter!(scatter_avg_coupling, spikes_i, fill(i, length(spikes_i)); label=false, xlim=xlims, scatter_style...)
end

combined_scatter = Plots.plot(scatter_no_coupling, scatter_avg_coupling; layout = (1, 2))
Plots.savefig(combined_scatter, joinpath(@__DIR__, "gaba_coupling_spikes_comparison.svg"))


prob_pair_coupling = DE.ODEProblem(gaba_pairwise_coupling!, u0, (0.0, Tmax), g_lg)
sol_pair_coupling = DE.solve(prob_pair_coupling, OrdinaryDiffEqLowOrderRK.Euler(), dt=0.02, saveat=0.1, save_idxs = 1:N)
scatter_pair_coupling = Plots.plot(title = "pairwise coupling", xlabel = "Time (ms)", xlim=xlims, grid=false, framestyle =:box)
for i in 1:N
    spikes_i = Utils.spike_times(sol_pair_coupling.t, sol_pair_coupling[i, :], GABA_THRESHOLD)
    Plots.scatter!(scatter_pair_coupling, spikes_i, fill(i, length(spikes_i)); label=false, xlim=xlims, scatter_style...)
end
all_scatter = Plots.plot(scatter_avg_coupling, scatter_pair_coupling; layout = (1, 2))
Plots.savefig(all_scatter, joinpath(@__DIR__, "gaba_coupling_spikes_avg_and_pairwise_comparison.svg"))