
module Parameters

export c_m
export g_bar_K, g_bar_Ca, g_bar_KCa, g_bar_sNa, g_bar_Na, g_bar_Nag, g_bar_Kg, g_bar_AMPA_GABA, g_bar_NMDA_DA, g_el, g_bar_NMDA_GABA
export E_h, E_K, E_Ca, E_Na, E_l, E_lg, E_NMDA, E_AMPA, E_GABA
export tau_act, tau_deact, tau_des, tau_desrel, tau_nact, tau_ndeact, tau_gact, tau_gdeact
export g_h, g_GIRK, g_AMPA_DA, g_GABA

export ModelParameters

export AMPA_activation_desensitization, NMDA_activation, GABA_gating_differential
export s_act_AMPA_inf, s_act_NMDA_inf, s_des_AMPA_inf, GABA_inf


const c_m = 1.0::Float64                # Membrane capacitance of DA and GABA neurons

### conductances in mS/cm^2
const g_bar_K = 1.0::Float64            # Maximal potassium conductance on DA neuron
const g_bar_Ca = 2.5::Float64           # Maximal calcium conductance on DA neuron
const g_bar_KCa = 7.8::Float64          # Maximal calcium-dependent potassium conductance on DA neuron
const g_bar_sNa = 0.13::Float64         # Maximal subthreshold sodium conductance on DA neuron
const g_bar_Na = 50.0::Float64          # Maximal sodium conductance on DA neuron
const g_bar_Nag = 22.0::Float64         # Maximal sodium conductance on GABA neuron
const g_bar_Kg = 7.0::Float64           # Maximal potassium conductance on GABA neuron
const g_bar_AMPA_GABA = 0.8::Float64    # AMPA conductance on GABA neurons
const g_bar_NMDA_GABA = 0.5::Float64    # NMDA conductance on GABA neurons
const g_el = 0.02::Float64              # Gap junction coupling between GABA neurons
const g_bar_NMDA_DA = 18.0::Float64     # Maximal NMDA conductance on DA neuron

### potentials in mV
const E_h = -20.0::Float64              # HCN reversal potential on DA neuron 
const E_K = -90.0::Float64              # Potassium reversal potential on DA and GABA neurons
const E_Ca = 50.0::Float64              # Calcium reversal potential on DA neuron
const E_Na = 55.0::Float64              # Sodium reversal potential on DA and GABA neurons
const E_l = -35.0::Float64              # Leak reversal potential on DA neuron
const E_lg = -51.0::Float64             # Leak reversal potential on GABA neuron
const E_NMDA = 0.0::Float64             # NMDA reversal potential on DA and GABA neurons
const E_AMPA = 0.0::Float64             # AMPA reversal potential on DA and GABA neurons
const E_GABA = -90.0::Float64           # GABA reversal potential on DA neuron

### times in ms
const tau_act = 1.0::Float64            # AMPA receptor activation time on DA and GABA neurons
const tau_deact = 1.6::Float64          # AMPA receptor deactivation time on DA and GABA neurons
const tau_des = 6.1::Float64            # AMPA receptor desensitization time
const tau_desrel = 40.0::Float64        # AMPA receptor release from desensitization time
const tau_nact = 7.0::Float64           # NMDA receptor activation time on DA and GABA neurons
const tau_ndeact = 170.0::Float64       # NMDA receptor deactivation time on DA and GABA neurons
const tau_gact = 0.08::Float64          # GABA receptor activation time on DA and GABA neurons
const tau_gdeact = 10.0::Float64        # GABA receptor deactivation time on DA and GABA neurons

### EtOH dependent conductances in mS/cm^2
const P_0_g_h = 0.2::Float64            # HCN maximal conductance at zero EtOH concentration
const P_M_g_h = 0.8::Float64            # HCN maximal conductance at 3 g/kg EtOH concentration
const P_0_g_GIRK = 0.08::Float64        # GIRK maximal conductance at zero EtOH concentration
const P_M_g_GIRK = 0.1::Float64         # GIRK maximal conductance at 3 g/kg EtOH concentration
const P_0_g_AMPA_DA = 3.0::Float64      # AMPA maximal conductance at zero EtOH concentration
const P_M_g_AMPA_DA = 12.0::Float64     # AMPA maximal conductance at 3 g/kg EtOH concentration
const P_0_g_GABA = 1.2::Float64         # GABA maximal conductance at zero EtOH concentration
const P_M_g_GABA = 4.8::Float64         # GABA maximal conductance at 3 g/kg EtOH concentration

@inline sigmoidal_function(x, P_0, P_M) = P_0 + (P_M - P_0) / (1 + exp(-(x - 0.4) / 0.1))

@inline g_h(x) = sigmoidal_function(x, P_0_g_h, P_M_g_h)
@inline g_GIRK(x) = sigmoidal_function(x, P_0_g_GIRK, P_M_g_GIRK)
@inline g_AMPA_DA(x) = sigmoidal_function(x, P_0_g_AMPA_DA, P_M_g_AMPA_DA)

@inline g_GABA(x) = P_0_g_GABA + (P_M_g_GABA - P_0_g_GABA) / (1 + exp(-(x - 0.8) / 0.1))

# treat x as normalized EtOH concentration, i.e. x = EtOH / 3.0
@inline denormalized_sigmoid_1(x, P_0, P_M) = P_0 + (P_M - P_0) / (1.0 + exp(-(x - 1.2) / 0.3))
@inline denormalized_sigmoid_2(x, P_0, P_M) = P_0 + (P_M - P_0) / (1.0 + exp(-(x - 2.4) / 0.3))
@inline denormalized_g_h(x) = denormalized_sigmoid_1(x, P_0_g_h, P_M_g_h)
@inline denormalized_g_GIRK(x) = denormalized_sigmoid_1(x, P_0_g_GIRK, P_M_g_GIRK)
@inline denormalized_g_AMPA_DA(x) = denormalized_sigmoid_1(x, P_0_g_AMPA_DA, P_M_g_AMPA_DA)
@inline denormalized_g_GABA(x) = denormalized_sigmoid_2(x, P_0_g_GABA, P_M_g_GABA)


@inline j_sigmoid(x::Float64) = 1.0 / (1.0 + exp(-(x - 9.0) / 1.3))

"""
Parameters for the VTA circuit model
Conventions:
- `g_l` is an array of length N_DA
- `g_lg` is an array of length N_GABA
- `GABA_DA_connections` is a matrix of shape (10, N_DA)
"""
struct ModelParameters
    N_DA::Int64                         # number of DA neurons
    N_GABA::Int64                       # number of GABA neurons

    g_l::Vector{Float64}                # vector of leak conductances of DA neurons
    # in di Volo initialised uniformly in [0.13, 0.23]

    g_gl::Vector{Float64}               # vector of leak conductances of GABA neurons
    # in di Volo initialised by 0.05 + 0.05 * (r - 0.5), where r ~ U(0, 1)

    GABA_DA_connections::Matrix{Int64}  # column i holds indices of which GABA neurons project to DA neuron i
    glu_input::Vector{Float64}

    EtOH::Float64                       # alcohol concentration in g/kg
    g_h::Float64                        # HCN conductance on DA neurons, depends on EtOH
    g_GIRK::Float64                     # GIRK conductance on DA neurons, depends on EtOH
    g_AMPA_DA::Float64                  # AMPA conductance on DA neurons, depends on EtOH
    g_GABA::Float64                     # GABA conductance on DA neurons, depends on EtOH
end

@inline function AMPA_activation_desensitization(j::Float64, s_act::Float64, s_des::Float64)
    d_s_act = j * (1.0 - s_act) / tau_act - (1.0 - j) * s_act / tau_deact
    d_s_des = (1.0 - j) * (1.0 - s_des) / tau_desrel - j * s_des / tau_des

    return d_s_act, d_s_des
end

# for no cumulative input
const s_act_AMPA_inf = (j_sigmoid(0.0) / tau_act) / ((j_sigmoid(0.0) / tau_act) + ((1.0 - j_sigmoid(0.0)) / tau_deact))
const s_des_AMPA_inf = ((1.0 - j_sigmoid(0.0)) / tau_desrel) / (((1.0 - j_sigmoid(0.0)) / tau_desrel) + (j_sigmoid(0.0) / tau_des))
const s_act_NMDA_inf = (j_sigmoid(0.0) / tau_nact) / ((j_sigmoid(0.0) / tau_nact) + ((1.0 - j_sigmoid(0.0)) / tau_ndeact))

@inline NMDA_activation(j, s_act) = return  j * (1.0 - s_act) / tau_nact - (1.0 - j) * s_act / tau_ndeact

@inline function GABA_gating_differential(v::Float64, GABA::Float64)
    g_spike = 1.0 / (1.0 + exp(-v / 2.0))

    return g_spike * (1.0 - GABA) / tau_gact - (1.0 - g_spike) * GABA / tau_gdeact
end
@inline function GABA_inf(v::Float64)
    g_spike = 1.0 / (1.0 + exp(-v / 2.0))
    return (g_spike / tau_gact) / ((g_spike / tau_gact) + (1.0 - g_spike) / tau_gdeact)
end


end