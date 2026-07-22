module SmallNetwork

include("parameters.jl")
include("equations.jl")


ENV["QT_QPA_PLATFORM"] = "xcb"

const EtOH = 0.0

# MODEL PARAMETERS
const N_DA = 1
const N_GABA = 10

# derived parameters
const g_h = Parameters.g_h(EtOH)
const g_GIRK = Parameters.g_GIRK(EtOH)
const g_AMPA_DA = Parameters.g_AMPA_DA(EtOH)
const g_GABA = Parameters.g_GABA(EtOH)

function small_network!(du, u, p, t)

    ### synaptic input
    j_index = clamp(floor(Int64, t) + 1, firstindex(p.glu_input), lastindex(p.glu_input))
    j_t = @inbounds p.glu_input[j_index]

    # AMPA activation and desensitization
    s_act_AMPA = u[1]
    s_des_AMPA = u[2]
    du[1], du[2] = Parameters.AMPA_activation_desensitization(j_t, s_act_AMPA, s_des_AMPA)
    p_AMPA = s_act_AMPA * s_des_AMPA 

    # NMDA activation
    s_act_NMDA = u[3]
    du[3] = Parameters.NMDA_activation(j_t, s_act_NMDA)
    p_NMDA = s_act_NMDA
    

    # setup du and u layout for DA and GABA part
    index_DA_start = 4
    index_DA_end = index_DA_start + N_DA * 6 - 1

    DA_u = reshape((@view u[index_DA_start:index_DA_end]), N_DA, 6)
    DA_du = reshape((@view du[index_DA_start:index_DA_end]), N_DA, 6)

    index_GABA_start = index_DA_end + 1
    index_GABA_end = index_GABA_start + N_GABA * 4 - 1
    
    GABA_u = reshape((@view u[index_GABA_start:index_GABA_end]), N_GABA, 4)
    GABA_du = reshape((@view du[index_GABA_start:index_GABA_end]), N_GABA, 4)

    ### DA Neurons
    v = @view DA_u[:, 1]
    Ca = @view DA_u[:, 2]
    m = @view DA_u[:, 3]
    h = @view DA_u[:, 4]
    q = @view DA_u[:, 5]
    # empty placeholder for now
    dopamine = @view DA_u[:, 6]

    dv = @view DA_du[:, 1]
    dCa = @view DA_du[:, 2]
    dm = @view DA_du[:, 3]
    dh = @view DA_du[:, 4]
    dq = @view DA_du[:, 5]
    ddopamine = @view DA_du[:, 6]

    @inbounds for i in 1:N_DA
        GABA = 0.0
        for j in 1:10
            GABA += GABA_u[p.GABA_DA_connections[j, i], 4]
        end

        GABA /= 10.0

        v_i = v[i]
        Ca_i = Ca[i]

        g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v_i)

        dv[i] = Parameters.g_bar_K * Equations.DA.k_gating(v_i) * (Parameters.E_K - v_i) +                          # I_K
            g_Ca * (Parameters.E_Ca - v_i) +                                                                        # I_Ca
            Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca_i) * (Parameters.E_K - v_i) +                        # I_KCa
            Parameters.g_bar_sNa * Equations.DA.sNa_gating(v_i) * (Parameters.E_Na - v_i) +                         # I_sNa
            g_GIRK * (Parameters.E_K - v_i) +                                                                       # I_GIRK, technically should inlcude S_D2 part but this is 1 anyway if not dependend on DA concentration
            g_h * q[i] * (Parameters.E_h - v_i) +                                                                   # I_h
            p.g_l[i] * (Parameters.E_l - v_i) +                                                                     # I_l
            Parameters.g_bar_Na * m[i]^3 * h[i] * (Parameters.E_Na - v_i) +                                         # I_Na
            g_AMPA_DA * p_AMPA * (Parameters.E_AMPA - v_i) +                                                        # I_AMPA
            Parameters.g_bar_NMDA_DA * Equations.Synapses.nmda_gating(v_i) * p_NMDA * (Parameters.E_NMDA - v_i) +   # I_NMDA
            g_GABA * GABA * (Parameters.E_GABA - v_i)                                                               # I_GABA
            # 3.0 * GABA * (Parameters.E_GABA - v_i)                                                               # I_GABA
        
        dCa[i] = Equations.DA.Ca_differential(Ca_i, v_i, g_Ca, p.g_l[i], Parameters.E_Ca)

        dm[i], dh[i], dq[i] = Equations.DA.gating_derivatives(v_i, m[i], h[i], q[i])
    end

    ### GABA neurons
    v = @view GABA_u[:, 1]
    n = @view GABA_u[:, 2]
    h = @view GABA_u[:, 3]
    GABA = @view GABA_u[:, 4]
    
    dv = @view GABA_du[:, 1]
    dn = @view GABA_du[:, 2]
    dh = @view GABA_du[:, 3]
    dGABA = @view GABA_du[:, 4]

    v_gaba_average = sum(v) / N_GABA

    @inbounds for i in 1:N_GABA
        v_i = v[i]

        dv[i] = Parameters.g_bar_Nag * Equations.GABA.m_inf(v_i)^3 * h[i] * (Parameters.E_Na - v_i) +               # I_Na
            Parameters.g_bar_Kg * n[i]^4 * (Parameters.E_K - v_i) +                                                 # I_K
            p.g_gl[i] * (Parameters.E_lg - v_i) +                                                                   # I_l
            Parameters.g_el * (v_gaba_average - v_i) +                                                              # I_el
            # Parameters.g_el * N_GABA * (v_gaba_average - v_i) +                                                              # I_el
            Parameters.g_bar_NMDA_GABA * Equations.Synapses.nmda_gating(v_i) * p_NMDA * (Parameters.E_NMDA - v_i) +     # I_NMDA
            Parameters.g_bar_AMPA_GABA * p_AMPA * (Parameters.E_AMPA - v_i) 

        dn[i], dh[i] = Equations.GABA.gating_derivatives(v_i, n[i], h[i])

        dGABA[i] = Parameters.GABA_gating_differential(v_i, GABA[i])
    end
end

### end module
end

import Plots
import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK
import Random
import Distributions

import StatsBase

include("glu_spikes.jl")
include("parameters.jl")
include("equations.jl")
include("utils.jl")

Random.seed!(1234)

function run_simulation(Tmax::Float64, nu_glu::Float64, N_s::Float64)

    ### GENERATE GLU INPUT
    spikes, _ = Glu.glu_spikes(50, Tmax / 1000, nu_glu, N_s, 4.0, 5.0)
    # convert spike times to ms
    spikes *= 1000
    # cumulative_signal[i] = number of spikes between [i -1, i) where i an integer and represents time in ms
    cumulative_signal = Glu.bin_spike_counts(spikes, Tmax)
    # the"nonlinear summation"
    j = Parameters.j_sigmoid.(cumulative_signal)

    ### set initial conditions

    u0 = zeros(3 + SmallNetwork.N_DA * 6 + SmallNetwork.N_GABA * 4)

    u0[1] = Parameters.s_act_AMPA_inf
    u0[2] = Parameters.s_des_AMPA_inf
    u0[3] = Parameters.s_act_NMDA_inf

    index_DA_start = 4
    index_DA_end = index_DA_start + SmallNetwork.N_DA * 6 - 1
    u0_DA = reshape((@view u0[index_DA_start:index_DA_end]), SmallNetwork.N_DA, 6)

    u0_DA[:, 1] .= -60.0
    u0_DA[:, 2] .= 40.0
    u0_DA[:, 3] = Equations.DA.m_inf.(u0_DA[:, 1])
    u0_DA[:, 4] = Equations.DA.h_inf.(u0_DA[:, 1])
    u0_DA[:, 5] = Equations.DA.q_inf.(u0_DA[:, 1])


    index_GABA_start = index_DA_end + 1
    index_GABA_end = index_GABA_start + SmallNetwork.N_GABA * 4 - 1
    u0_GABA = reshape((@view u0[index_GABA_start:index_GABA_end]), SmallNetwork.N_GABA, 4)

    u0_GABA[:, 1] .= -40.0
    u0_GABA[:, 2] = Equations.GABA.n_inf.(u0_GABA[:, 1])
    u0_GABA[:, 3] = Equations.GABA.h_inf.(u0_GABA[:, 1])
    u0_GABA[:, 4] = Parameters.GABA_inf.(u0_GABA[:, 1])

    ### set up model struct
    p = Parameters.ModelParameters(
        SmallNetwork.N_DA,
        SmallNetwork.N_GABA,
        [0.18],
        # rand(Distributions.Uniform(0.13, 0.23), N_DA),
        0.05 .+ 0.05 .* (rand(Distributions.Uniform(), SmallNetwork.N_GABA) .- 0.5),
        reshape(collect(1:10), 10, 1),
        # hcat((Random.randperm(N_GABA) for _ in 1:N_DA)...),
        j,
        0.0
    )


    ### define ODE and solver
    prob = DE.ODEProblem(SmallNetwork.small_network!, u0, (0, Tmax), p)
    sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, save_idxs = collect(4:(4 + SmallNetwork.N_DA - 1)), saveat = 0.1)


    ### quantitative DA response
    # rate
    frequency = Utils.average_spike_frequency(sol.t / 1000, sol[1, :], -40.0)

    # interspike intervals 
    da_spikes = Utils.spike_times(sol.t, sol[1, :], -40.0)

    return sol, frequency, Utils.cv_isi(da_spikes), Utils.spikes_within_bursts(da_spikes)
    
end