import OrdinaryDiffEq as DE
import Plots
import OrdinaryDiffEqLowOrderRK
import DiffEqCallbacks as CB

include("parameters.jl")
include("glu_spikes.jl")
include("utils.jl")


ENV["QT_QPA_PLATFORM"] = "xcb"

const EPS = 1e-5

# to compute g_Ca
const k = 160.0

# I_h and I_GIRK depend on ethanol concentration
const EtOh = 0.0

# Ca differential
const beta = 0.00023 
const r = 0.2
const zF = 0.019298
const PCa = 1.9231

@inline function alpha_c(v)
    if abs(v + 52.0) > EPS
        return -0.0032 * (v + 52) / (exp(-(v + 52) / 3.0) - 1.0)
    else
        return -0.0032 * EPS / (exp(- EPS / 3.0) - 1.0)
    end
end
@inline beta_c(v) = 0.05 * exp(-(v + 57) / 40.0)

@inline function alpha_m(v)
    if abs(v + 39.0) > EPS
        return -0.32 * (v + 39.0) / (exp(-(v + 39.0) / 4.0) - 1.0)
    else
        return -0.32 * EPS / (exp(-EPS / 4.0) - 1.0)
    end
end
@inline function beta_m(v) 
    if abs(v + 4.0) > EPS
        return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5.0) - 1.0)
    else
        return 0.28 * EPS / (exp(EPS / 5.0) - 1.0)
    end
end

@inline alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
@inline beta_h(v) = 1.25 / (1.0 + exp(-(v + 24.0) / 5.0))


@inline Q(v) = 1 / (1 + exp((v + 70) / 10))
@inline tau_q(v) = 320 + 1850 * exp(-(v + 80) / 18)

### SIMULATION PARAMETERS
Tmax = 200_000.0 # in ms
nu_glu = 50.0
N_s = 0.12

spikes, indices = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0)
spikes *= 1000
sort!(spikes)

spike_bins = Glu.bin_spike_counts(spikes, Tmax)
function update_glu_count!(integrator) 
    bin = clamp(floor(Int, integrator.t) + 1, firstindex(spike_bins), lastindex(spike_bins))
    integrator.u[10] = spike_bins[bin]
end

function da!(du, u, p, t)

    v, Ca, S_D2, m, h, q, s_act_AMPA, s_des_AMPA, s_act_NMDA, cumulative_signal = u

    p_AMPA = s_act_AMPA * s_des_AMPA
    p_NMDA = s_act_NMDA

    g_Ca = Parameters.g_bar_Ca * (alpha_c(v) / (alpha_c(v) + beta_c(v)))^4
    g_KCa = Parameters.g_bar_KCa * Ca^4 / (Ca^4 + k^4)
    g_K = Parameters.g_bar_K / (1.0 + exp(-(v + 10.0) / 7.0))
    g_sNa = Parameters.g_bar_sNa / (1.0 + exp(-(v + 50.0) / 5.0))
    g_Na = Parameters.g_bar_Na * m^3 * h

    g_l = 0.18

    g_NMDA = Parameters.g_bar_NMDA_DA / (1.0 + 0.1 * 1.4 * exp(-0.062 * v))

    #dv/dt
    du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
        g_KCa * (Parameters.E_K - v) +                          # I_KCa
        g_K * (Parameters.E_K - v) +                            # I_K
        g_sNa * (Parameters.E_Na - v) +                         # I_sNa
        g_Na * (Parameters.E_Na - v) +                          # I_Na
        g_l * (Parameters.E_l - v) +                            # I_l
        Parameters.g_h(EtOh) * q * (Parameters.E_h - v) +       # I_h
        Parameters.g_GIRK(EtOh) * S_D2 * (Parameters.E_K - v) + # I_GIRK
        g_NMDA * p_NMDA * (Parameters.E_NMDA - v) +             # I_NMDA
        Parameters.g_AMPA_DA(EtOh) * p_AMPA * (Parameters.E_AMPA - v) # I_AMPA


    #dCa/dt
    du[2] = 2 * (beta / r) * ((g_Ca + 0.1 * g_l) * (Parameters.E_Ca - v) / zF - PCa * Ca)

    #dS_D2/dt
    du[3] = (1 - S_D2) / 500

    #dm/dt
    du[4] = alpha_m(v) * (1.0 - m) - beta_m(v) * m

    #dh/dt
    du[5] = alpha_h(v) * (1.0 - h) - beta_h(v) * h

    #dq/dt
    du[6] = (Q(v) - q) / tau_q(v)


    j = 1.0 / (1.0 + exp(-(cumulative_signal - 9.0) / 1.3))

    # s_act_AMPA
    du[7] = j * (1.0 - s_act_AMPA) / Parameters.tau_act - (1.0 - j) * s_act_AMPA / Parameters.tau_deact

    # s_des_AMPA
    du[8] = (1.0 - j) * (1.0 - s_des_AMPA) / Parameters.tau_desrel - j * s_des_AMPA / Parameters.tau_des

    # s_act_NMDA
    du[9] = j * (1.0 - s_act_NMDA) / Parameters.tau_nact - (1.0 - j) * s_act_NMDA / Parameters.tau_ndeact


    # cumulative signal 
    du[10] = 0.0

end


# initial conditions for v and Ca taken from Matlab implementation of Morozova 2016
v_init = -60.0

m_steady(v) = alpha_m(v) / (alpha_m(v) + beta_m(v))
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))

u0 = [v_init,
    40.0, # Ca 
    1.0, # S_D2
    m_steady(v_init), h_steady(v_init), Q(v_init), 0.0, 1.0, 0.0, 0.0]
tspan = (0, Tmax)

prob = DE.ODEProblem(da!, u0, tspan, ())

spike_callback = CB.PresetTimeCallback(1.0:Tmax, update_glu_count!)
sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(); dt = 0.02, saveat = 0.25, callback = spike_callback)

# plt = Plots.plot(sol, idxs = [1, 2], label = ["v [mV]" "Ca [mu M]"], xlabel="Time [ms]")
# plt = Plots.plot(sol, idxs = [1], label = "v [mV]", xlabel="Time [ms]")
# plt = Plots.plot(sol, idxs = [9], label = "P_NMDA", xlabel="Time [ms]")
# plt = Plots.plot(sol.t, sol[7, :] .* sol[8, :], label = "P_AMPA", xlabel="Time [ms]")
# display(plt)

avg_fr = Utils.average_spike_frequency(sol.t / 1000, sol[1, :], -40.0)
println("nu_glu: $nu_glu Hz, N_s: $N_s, average frequency: $avg_fr Hz")
