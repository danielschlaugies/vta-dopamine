import Plots
import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK


using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

function da_neuron!(du, u, p, t)
    v, Ca, h, q = u

    m = Equations.DA.m_inf(v)

    g_Ca = Parameters.g_bar_Ca * Equations.DA.ca_gating(v)
    g_KCa = Parameters.g_bar_KCa * Equations.DA.k_ca_gating(Ca)
    g_K = Parameters.g_bar_K * Equations.DA.k_gating(v)
    g_sNa = Parameters.g_bar_sNa * Equations.DA.sNa_gating(v)
    g_Na = Parameters.g_bar_Na * m^3 * h

    g_l = 0.18
    

    EtOh = 0.0
    if (20_000.0 <= t <= 30_000.0) || (40_000.0 <= t <= 50_000.0)
        EtOh = 1.5
    end


    # dv/dt
    du[1] = g_Ca * (Parameters.E_Ca - v) +                      # I_Ca
        g_KCa * (Parameters.E_K - v) +                          # I_KCa
        g_K * (Parameters.E_K - v) +                            # I_K
        g_sNa * (Parameters.E_Na - v) +                         # I_sNa
        g_Na * (Parameters.E_Na - v) +                          # I_Na
        g_l * (Parameters.E_l - v) +                            # I_l
        Parameters.g_GIRK(EtOh) * (Parameters.E_K - v)   # I_GIRK

    if t <= 30_000.0
        du[1] += Parameters.g_h(EtOh) * q * (Parameters.E_h - v)# I_h
    end

    du[2] = Equations.DA.Ca_differential(Ca, v, g_Ca, g_l, Parameters.E_Ca)

    du[3], du[4] = Equations.DA.gating_derivatives(v, h, q)
end

v_init = -60.0
u0 = [v_init, 40.0, Equations.DA.h_inf(v_init), Equations.DA.q_inf(v_init)]
tspan = (0, 50_000.0)
prob = DE.ODEProblem(da_neuron!, u0, tspan, ())
sol = DE.solve(prob, OrdinaryDiffEqLowOrderRK.Euler(), dt = 0.02, saveat = 0.1)

t = sol.t
v = sol[1, :]

# v_plot = Plots.plot(t, v, xlabel = "Time (ms)", ylabel = "Voltage (mV)",label = "Voltage trace", color =:black, linewidth = 0.5, legend = :topright)

no_EtOh_I_h_mask = t .<= 20_000.0
no_EtOh_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[no_EtOh_I_h_mask] / 1000, v[no_EtOh_I_h_mask], -40.0)
# modulation_plot = Plots.plot([0, 20_000.0], [no_EtOh_I_h_frequency, no_EtOh_I_h_frequency], label = "No EtOH, I_h present", ylabel = "Avg. Spike Frequency (Hz)", color = :blue, linewidth = 2.0)

EtOh_I_h_mask = 20_000.0 .<= t .<= 30_000.0
EtOh_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[EtOh_I_h_mask] / 1000, v[EtOh_I_h_mask], -40.0)
# Plots.plot!(modulation_plot, [20_000.0, 30_000.0], [EtOh_I_h_frequency, EtOh_I_h_frequency], label = "EtOH, 1.5 g/kg, I_h present", color = :red, linewidth = 2.0)

no_EtOh_no_I_h_mask = 30_000.0 .<= t .<= 40_000.0
no_EtOh_no_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[no_EtOh_no_I_h_mask] / 1000, v[no_EtOh_no_I_h_mask], -40.0)
# Plots.plot!(modulation_plot, [30_000.0, 40_000.0], [no_EtOh_no_I_h_frequency, no_EtOh_no_I_h_frequency], label = "No EtOH, I_h blocked", color = :green, linewidth = 2.0)

EtOh_no_I_h_mask = 40_000.0 .<= t .<= 50_000.0
EtOh_no_I_h_frequency = VTADopamine.Utils.average_spike_frequency(t[EtOh_no_I_h_mask] / 1000, v[EtOh_no_I_h_mask], -40.0)
# Plots.plot!(modulation_plot, [40_000.0, 50_000.0], [EtOh_no_I_h_frequency, EtOh_no_I_h_frequency], label = "EtOH, 1.5 g/kg, I_h blocked", color = :orange, linewidth = 2.0)


# plt = Plots.plot(modulation_plot, v_plot, layout = (2, 1), size=(800, 600), xlim=(10_000, 50_000), xticks=([10_000, 20_000, 30_000, 40_000, 50_000], ["10", "20", "30", "40", "50"]), xlabel = "Time (s)", legend = :topright)


# codex part
# Plot in seconds; the model itself remains in milliseconds.
t_s = t .* 1e-3

# Color encodes EtOH; line style encodes Iₕ availability.
no_etoh_color = Plots.RGB(0.000, 0.447, 0.698)
etoh_color    = Plots.RGB(0.835, 0.369, 0.000)
trace_color   = Plots.RGB(0.15, 0.15, 0.15)

epochs = [
    (10.0, 20.0, no_EtOh_I_h_frequency,    false, true),
    (20.0, 30.0, EtOh_I_h_frequency,        true,  true),
    (30.0, 40.0, no_EtOh_no_I_h_frequency, false, false),
    (40.0, 50.0, EtOh_no_I_h_frequency,     true,  false),
]

epoch_rates = getindex.(epochs, 3)
rate_bottom = max(0.0, minimum(epoch_rates) - 0.45)
rate_top = maximum(epoch_rates) + 0.55

# Panel a: interval-averaged firing rates
rate_plot = Plots.plot(
    xlims = (10, 50),
    ylims = (rate_bottom, rate_top),
    ylabel = "Mean firing rate (Hz)",
    xticks = false,
    yticks = 1:1:3,
    legend = false,
    framestyle = :box,
    xgrid = false,
    ygrid = true,
    gridalpha = 0.18,
    # title = "a",
    # titlelocation = :left,
)

# Light shading identifies EtOH exposure in both panels.
Plots.vspan!(rate_plot, [20, 30];
    color = etoh_color, alpha = 0.07, label = "")
Plots.vspan!(rate_plot, [40, 50];
    color = etoh_color, alpha = 0.07, label = "")

# Iₕ blockade begins at 30 s.
Plots.vline!(rate_plot, [30];
    color = :gray45, linestyle = :dash, linewidth = 1, label = "")

yspan = rate_top - rate_bottom
label_padding = 0.06 * yspan

etoh_label_y = rate_bottom + label_padding
for (x0, x1, rate, has_etoh, ih_present) in epochs
    color = has_etoh ? etoh_color : no_etoh_color
    linestyle = ih_present ? :solid : :dash
    midpoint = (x0 + x1) / 2

    Plots.plot!(
        rate_plot,
        [x0 + 0.3, x1 - 0.3],
        [rate, rate];
        color,
        linestyle,
        linewidth = 3,
        label = "",
    )

    Plots.annotate!(
        rate_plot,
        midpoint,
        rate + 0.12,
        Plots.text("$(round(rate; digits=2)) Hz", 8),
    )

    condition = has_etoh ? "1.5 g/kg EtOH" : "0 g/kg EtOH"
    Plots.annotate!(
        rate_plot,
        midpoint,
        etoh_label_y,
        Plots.text(condition, 7),
    )
end

ih_label_y = rate_top - label_padding
Plots.annotate!(
    rate_plot,
    20,
    ih_label_y,
    Plots.text("Iₕ present", 9),
)
Plots.annotate!(
    rate_plot,
    40,
    ih_label_y,
    Plots.text("Iₕ blocked", 9),
)

first_visible = searchsortedfirst(t_s, 10.0)
last_visible = searchsortedlast(t_s, 50.0)
trace_indices = first_visible:last_visible

v_plot = Plots.plot(
    xlims = (10, 50),
    ylims = (-90, 60),
    xlabel = "Time (s)",
    ylabel = "Membrane potential (mV)",
    xticks = 10:10:50,
    yticks = -60:30:30,
    legend = false,
    framestyle = :box,
    xgrid = false,
    ygrid = true,
    gridalpha = 0.18,
    # title = "b",
    # titlelocation = :left,
)

Plots.vspan!(v_plot, [20, 30];
    color = etoh_color, alpha = 0.07, label = "")
Plots.vspan!(v_plot, [40, 50];
    color = etoh_color, alpha = 0.07, label = "")
Plots.vline!(v_plot, [30];
    color = :gray45, linestyle = :dash, linewidth = 1, label = "")

Plots.plot!(
    v_plot,
    t_s[trace_indices],
    v[trace_indices];
    color = trace_color,
    linewidth = 0.7,
    label = "",
)

layout = Plots.grid(2, 1; heights = [0.38, 0.62])

plt = Plots.plot(
    rate_plot,
    v_plot;
    layout,
    link = :x,
    size = (900, 650),
    fontfamily = "sans-serif",
    guidefontsize = 10,
    tickfontsize = 8,
    titlefontsize = 10,
    background_color = :white,
    foreground_color = :black,
)

# Plots.savefig(plt, joinpath(@__DIR__, "figure_3_B.svg"))
#end of codex part

Plots.savefig(plt, joinpath(@__DIR__, "figure_3_B.svg"))