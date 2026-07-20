import Plots
import OrdinaryDiffEq as DE
import DiffEqCallbacks as CB
import OrdinaryDiffEqLowOrderRK as LO

include("glu_spikes.jl")

ENV["QT_QPA_PLATFORM"] = "xcb"

Tmax = 10.0 # in seconds
nu_glu = 4.0 # in Hz
N_s = 0.30

spikes, indices = Glu.glu_spikes(50, Tmax, nu_glu, N_s, 4.0, 5.0)
# convert to ms
spikes *= 1000

sort!(spikes)


### Old method
function cumulative_signal(t)
    low_idx = searchsortedlast(spikes, t - 1.0) + 1
    # low_idx = searchsortedfirst(spikes, t - 1.0) 
    high_idx = searchsortedlast(spikes, t)

    return Float64(high_idx - low_idx + 1)
end


@inline j(x) = 1.0 / (1.0 + exp(-(x - 9.0) / 1.3))

t = 0.0:0.02:(Tmax * 1000 - 1)
p1 = Plots.plot(t, cumulative_signal.(t), label="spike times old method")
pj1 = Plots.plot(t, j.(cumulative_signal.(t)), label ="spike sigmoid old method", ylim=(0, 0.02))

### bin spikes to ms
binned_spikes = Glu.bin_spike_counts(spikes, Tmax * 1000)
function spikes_at_t(t)
    return binned_spikes[floor(Int, t) + 1]
end

p2 = Plots.plot(t, spikes_at_t.(t), label="spike times binned to ms")
pj2 = Plots.plot(t, j.(cumulative_signal_new.(t)), label ="spike sigmoid binned to ms", ylim=(0, 0.02))

### use timed callbacks for binned spikes

function ode_function(du, u, p, t)
    du[1] = .0
end

function set_glu_count!(integrator)
    tt = clamp(floor(Int, integrator.t), 1, Integer(Tmax * 1000))
    integrator.u[1] = binned_spikes[tt]
end

glu_callback = CB.PresetTimeCallback(1:(Tmax * 1000), set_glu_count!)

u0 = [0.0]
prob = DE.ODEProblem(ode_function, u0, (0, Tmax * 1000))
sol= DE.solve(prob, LO.Euler(), dt = 0.02, callback = glu_callback)

p3 = Plots.plot(sol.t, sol[1, :], label = "callbacked binned spike times")

Plots.plot(p1, p2, p3, layout = (3, 1), link=:x, xlim=(6_000, 6_100), xlabel="Time [ms]")