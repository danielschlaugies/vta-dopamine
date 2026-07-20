import OrdinaryDiffEq as DE
import DiffEqCallbacks as CB
import OrdinaryDiffEqLowOrderRK
import Distributions
import Plots

include("parameters.jl")
include("glu_spikes.jl")
include("utils.jl")

ENV["QT_QPA_PLATFORM"] = "xcb"

const EPS = 1e-5

@inline function alpha_m(v)
    if abs(v + 30) > EPS
        return 0.1 * (v + 30) / (1 - exp(-(v + 30) / 10))
    else
        return 0.1 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_m(v) = 4 * exp(-(v + 55) / 18)

@inline alpha_h(v) = 0.07 * exp(-(v + 53) / 20)
@inline beta_h(v) = 1 / (1 + exp(-(v + 23) / 10))

@inline function alpha_n(v)
    if abs(v + 29) > EPS
        return 0.01 * (v + 29) / (1 - exp(-(v + 29) / 10))
    else
        return 0.01 * EPS / (1 - exp(-EPS / 10))
    end
end
@inline beta_n(v) = 0.0875 * exp(-(v + 39) / 80)

const N = 50  # number of neurons

Tmax = 2000.0 # in ms
nu_glu = 20.0
N_s = 0.14
spikes, indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0)
spikes *= 1000
sort!(spikes)

spike_bins = Glu.bin_spike_counts(spikes, Tmax)

function update_glu_count!(integrator) 
    bin = clamp(floor(Int, integrator.t) + 1, firstindex(spike_bins), lastindex(spike_bins))
    integrator.u[4] = spike_bins[bin]
end

function gaba!(du, u, p, t)
    # synaptic input
    cumulative_signal = u[4]
    du[4] = 0.0

    j = 1.0 / (1.0 + exp(-(cumulative_signal - 9.0) / 1.3))

    # s_act_AMPA
    s_act_AMPA = u[1]
    du[1] = j * (1.0 - s_act_AMPA) / Parameters.tau_act - (1.0 - j) * s_act_AMPA / Parameters.tau_deact

    # s_des_AMPA
    s_des_AMPA = u[2]
    du[2] = (1.0 - j) * (1.0 - s_des_AMPA) / Parameters.tau_desrel - j * s_des_AMPA / Parameters.tau_des

    p_AMPA = s_act_AMPA * s_des_AMPA

    # s_act_NMDA
    s_act_NMDA = u[3]
    du[3] = j * (1.0 - s_act_NMDA) / Parameters.tau_nact - (1.0 - j) * s_act_NMDA / Parameters.tau_ndeact

    p_NMDA = s_act_NMDA

    

    u_matrix = reshape(@view(u[5:end]), N, 4)
    du_matrix = reshape(@view(du[5:end]), N, 4)

    v = @view u_matrix[:, 1]
    n = @view u_matrix[:, 2]
    h = @view u_matrix[:, 3]
    GABA = @view u_matrix[:, 4]

    v_total = sum(v)

    #dv/dt
    dv = @view du_matrix[:, 1]
    #dn/dt
    dn = @view du_matrix[:, 2]
    #dh/dt
    dh = @view du_matrix[:, 3]
    #dGABA/dt
    dGABA = @view du_matrix[:, 4]


    @inbounds for i in 1:N
        vi = v[i]
        ni = n[i]
        hi = h[i]
        GABA_i = GABA[i]

        am = alpha_m(vi)
        m_inf = am / (am + beta_m(vi))

        g_lg_i = p[i]

        g_nmda = Parameters.g_bar_NMDA_GABA / (1.0 + 0.1 * 1.4 * exp(-0.062 * vi))

        dv[i] = Parameters.g_bar_Nag * (m_inf)^3 * hi * (Parameters.E_Na - vi) +
            (Parameters.g_bar_Kg * (ni)^4 * (Parameters.E_K - vi)) + 
            (g_lg_i * (Parameters.E_lg - vi)) + 
            (Parameters.g_el * (v_total / N - vi)) +
            g_nmda * p_NMDA * (Parameters.E_NMDA - vi) + 
            Parameters.g_bar_AMPA_GABA * p_AMPA * (Parameters.E_AMPA - vi)


        dn[i] = alpha_n(vi) * (1 - ni) - beta_n(vi) * ni

        dh[i] = alpha_h(vi) * (1 - hi) - beta_h(vi) * hi

        g_spike = 1.0 / (1.0 + exp(-vi / 2.0))
        dGABA[i] = g_spike * (1.0 - GABA_i) / Parameters.tau_gact - (1.0 - g_spike) * GABA_i / Parameters.tau_gdeact

    end

end


n_steady(v) = alpha_n(v) / (alpha_n(v) + beta_n(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

# initial conditions for v taken from Matlab implementation of Morozova 2016
u0 = zeros(4 + N * 4)
u0[1] = 0.0
u0[2] = 1.0
u0[3] = 0.0

u0[4] = 0.0

u00 = reshape(@view(u0[5:end]), N, 4)
u00[:, 1] .= rand(Distributions.Uniform(-90.0, -60.0), N)
u00[:, 2] .= n_steady.(u00[:, 1])
u00[:, 3] .= h_steady.(u00[:, 1])

tspan = (0, Tmax)

g_lg = 0.05 .+ 0.05 .* (rand(Distributions.Uniform(), N) .- 0.5)

prob = DE.ODEProblem(gaba!, u0, tspan, g_lg)

synaptic_callback = CB.PresetTimeCallback(1.0:Tmax, update_glu_count!)

sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat=0.25, callback = synaptic_callback)

s_act_AMPA = sol[1, :]
s_des_AMPA = sol[2, :]
s_act_NMDA = sol[3, :]

p1 = Plots.plot(sol.t, s_act_AMPA .* s_des_AMPA, label = "p_AMPA", xlabel = "Time [ms]")
p2 = Plots.plot(sol.t, s_act_NMDA, label = "p_NMDA", xlabel = "Time [ms]")


v_g_1 = sol[5, :]
v_g_2 = sol[6, :]
v_g_3 = sol[7, :]

p_g_1 = Plots.plot(sol.t, v_g_1, label ="v_1 [mV]", xlabel="Time [ms]")
p_g_2 = Plots.plot(sol.t, v_g_2, label ="v_2 [mV]", xlabel="Time [ms]")
p_g_3 = Plots.plot(sol.t, v_g_3, label ="v_3 [mV]", xlabel="Time [ms]")

# plt = Plots.plot(p1, p2, p_g_1, p_g_2, p_g_3, layout = (5, 1), link=:x)
plt = Plots.plot(p_g_1, p_g_2, p_g_3, layout = (3, 1), link=:x)
display(plt)

avg_fr = 0.0
for i in 1:N
    global avg_fr
    v_i = [c[3 + i] for c in sol.u]
    avg_fr += Utils.average_spike_frequency(sol.t / 1000, v_i, 0)
end
avg_fr /= 50

println("nu_glu: $nu_glu, N_s: $N_s, average frequency: $avg_fr")