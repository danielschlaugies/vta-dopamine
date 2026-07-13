import OrdinaryDiffEq as DE
import DiffEqCallbacks
import Plots

include("equations.jl")
include("glu_spikes.jl")
# include("parameters.jl")

import ComponentArrays
using ComponentArrays


ENV["QT_QPA_PLATFORM"] = "xcb"

### generate model input and set maximum simulation time
N_Glu = 50
Glu_rate = 30.0 # in Hz
synchrony = 0.18
Tmax = 50.0 # in seconds

spikes, indices = Glu.glu_spikes(N_Glu, Tmax, Glu_rate, synchrony, 4.0, 5.0)

# rescale from seconds to ms
spikes *= 1000.0

### setup model
model_parameters = Equations.Parameters.ModelParameters(
    1, #DA neurons
    1, #GABA neurons

    [0.18], # leak conductance for DA neuron
    [0.05], # leak conductance for GABA neuron 
    reshape([1], 1, 1), # connection matrix

    0.0, # EtOH concentration
)

# timespan of simulation
tspan = (0, Tmax * 1000)


### initial values
v_da_init = -60.0
Ca_init = 40.0
v_GABA_init = -40.0

# initial values as in Matlab implementation of Morozova 2016

da0 = zeros(model_parameters.N_DA, 7)
gaba0 = zeros(model_parameters.N_GABA, 4)

da0[:, 1] .= v_da_init
da0[:, 2] .= Ca_init
da0[:, 3] .= 1.0 # S_D2
da0[:, 4] .= Equations.m_DA_steady(v_da_init)
da0[:, 5] .= Equations.h_DA_steady(v_da_init)
da0[:, 6] .= Equations.Q_steady(v_da_init)
da0[:, 7] .= 0.0 # dopamine

gaba0[:, 1] .= v_GABA_init
gaba0[:, 2] .= Equations.n_steady(v_GABA_init)
gaba0[:, 3] .= Equations.h_GABA_steady(v_GABA_init)
gaba0[:, 4] .= 0.0 # GABA

u0 = vcat(0.0, # initial cumulative signal
    0.0, # s_act_AMPA
    1.0, # s_des_AMPA =
    0.0, # s_act_NMDA
    vec(da0),
    vec(gaba0)
)

### define callbacks, i.e. implement glu spike inputs to the model
function increase_cumulative_signal!(integrator)
    integrator.u[1] += 1.0
end

function decrease_cumulative_signal!(integrator)
    integrator.u[1] = max(0, integrator.u[1] - 1.0)
end

increase_signal_callback = DiffEqCallbacks.PresetTimeCallback(spikes, increase_cumulative_signal!)
decrease_signal_callback = DiffEqCallbacks.PresetTimeCallback(spikes .+ 1, decrease_cumulative_signal!)

callback_set = DE.CallbackSet(increase_signal_callback, decrease_signal_callback)

### define ODE problem
prob = DE.ODEProblem(Equations.system!, u0, tspan, model_parameters, callback = callback_set)
# sol = DE.solve(prob, DE.Tsit5())
sol = DE.solve(prob)