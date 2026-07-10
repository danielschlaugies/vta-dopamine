
module Parameters

# TODO: export the constants

const c_m = 1::Float64                  # Membrane capacitance of DA and GABA neurons

### conductances in mS/cm^2
const g_bar_K = 1::Float64              # Maximal potassium conductance on DA neuron
const g_bar_Ca = 2.5::Float64           # Maximal calcium conductance on DA neuron
const g_bar_KCa = 7.8::Float64          # Maximal calcium-dependent potassium conductance on DA neuron
const g_bar_sNa = 0.13::Float64         # Maximal subthreshold sodium conductance on DA neuron
const g_bar_Na = 50::Float64            # Maximal sodium conductance on DA neuron
const g_bar_Nag = 22::Float64           # Maximal sodium conductance on GABA neuron
const g_bar_Kg = 7::Float64             # Maximal potassium conductance on GABA neuron
const b_bar_AMPA_GABA = 0.8::Float64    # AMPA conductance on GABA neurons
const b_bar_NMDA_GABA = 0.5::Float64    # NMDA conductance on GABA neurons
const g_el = 0.02::Float64              # Gap junction coupling between GABA neurons
const g_bar_NMDA_DA = 18::Float64       # Maximal NMDA conductance on DA neuron

### potentials in mV
const E_h = -20::Float64                # HCN reversal potential on DA neuron 
const E_K = -90::Float64                # Potassium reversal potential on DA and GABA neurons
const E_Ca = 50::Float64                # Calcium reversal potential on DA neuron
const E_Na = 55::Float64                # Sodium reversal potential on DA and GABA neurons
const E_l = -35::Float64                # Leak reversal potential on DA neuron
const E_lg = -51::Float64               # Leak reversal potential on GABA neuron
const E_NMDA = 0::Float64               # NMDA reversal potential on DA and GABA neurons
const E_AMPA = 0::Float64               # AMPA reversal potential on DA and GABA neurons
const E_GABA = -90::Float64             # GABA reversal potential on DA neuron

### times in ms
const tau_act = 1::Float64              # AMPA receptor activation time on DA and GABA neurons
const tau_deact = 1.6::Float64          # AMPA receptor deactivation time on DA and GABA neurons
const tau_des = 6.1::Float64            # AMPA receptor desensitization time
const tau_desrel = 40::Float64          # AMPA receptor release from desensitization time
const tau_nact = 7::Float64             # NMDA receptor activation time on DA and GABA neurons
const tau_ndeact = 170::Float64         # NMDA receptor deactivation time on DA and GABA neurons
const tau_gact = 0.08::Float64          # GABA receptor activation time on DA and GABA neurons
const tau_gdeact = 10::Float64          # GABA receptor deactivation time on DA and GABA neurons

### EtOH dependent conductances in mS/cm^2
const P_0_g_h = 0.2::Float64            # HCN maximal conductance at zero EtOH concentration
const P_M_g_h = 0.8::Float64            # HCN maximal conductance at 3 g/kg EtOH concentration
const P_0_g_GIRK = 0.08::Float64        # GIRK maximal conductance at zero EtOH concentration
const P_M_g_GIRK = 0.1::Float64         # GIRK maximal conductance at 3 g/kg EtOH concentration
const P_0_g_AMPA_DA = 3::Float64        # AMPA maximal conductance at zero EtOH concentration
const P_M_g_AMPA_DA = 12::Float64       # AMPA maximal conductance at 3 g/kg EtOH concentration
const P_0_g_GABA = 1.2::Float64         # GABA maximal conductance at zero EtOH concentration
const P_M_g_GABA = 4.8::Float64         # GABA maximal conductance at 3 g/kg EtOH concentration

@inline sigmoidal_function(x, P_0, P_M) = P_0 + (P_M - P_0) / (1 + exp(-(x - 0.4) / 0.1))

@inline g_h(x) = sigmoidal_function(x, P_0_g_h, P_M_g_h)
@inline g_GIRK(x) = sigmoidal_function(x, P_0_g_GIRK, P_M_g_GIRK)
@inline g_AMPA_DA(x) = sigmoidal_function(x, P_0_g_AMPA_DA, P_M_g_AMPA_DA)

@inline g_GABA(x) = P_0_g_GABA + (P_M_g_GABA - P_0_g_GABA) / (1 + exp(-(x - 0.8) / 0.1))

mutable struct DynamicModelState
    cumulative_signal::Float64
end

struct ModelParameters
    N_DA::Int64                         # number of DA neurons
    N_GABA::Int64                       # number of GABA neurons

    g_l::Vector{Float64}                # vector of leak conductances of DA neurons
                                        # in di Volo initialised uniformly in [0.13, 0.23]

    g_gl::Vector{Float64}               # vector of leak conductances of GABA neurons
                                        # in di Volo initialised by 0.05 + 0.05 * (r - 0.5), where r ~ U(0, 1)

    GABA_DA_connections::Matrix{Int64}  # column i holds indices of which GABA neurons project to DA neuron i

    EtOH::Float64                       # alcohol concentration in g/kg

    dynamic_state::DynamicModelState
end

end