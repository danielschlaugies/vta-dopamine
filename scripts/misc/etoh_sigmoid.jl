import Plots
using LaTeXStrings
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

EtOH = LinRange(0.0, 4.0, 500)

# sigmoid(x) = 1.0 / (1.0 + exp(-(x - 1.2) / 0.3))
# sigmoid(x) = 1.0 / (1.0 + exp(-(x - 0.4) / 0.1))
# sigmoid_2(x) = 1.0 / (1.0 + exp(-(x - 2.4) / 0.3))
# sigmoid_2(x) = 1.0 / (1.0 + exp(-(x - 0.8) / 0.1))

plt_no_xticks = Plots.plot(
    EtOH, [Parameters.denormalized_sigmoid_1.(EtOH, 0.0, 1.0), Parameters.denormalized_sigmoid_2.(EtOH, 0.0, 1.0)];
    label=[latexstring("normalized ", L"g_h,\, g_\textrm{GIRK},\, g_\textrm{AMPA}") latexstring("normalized ", L"g_\textrm{GABA}")],
    xticks=false,
    xlabel="EtOH concentration (g/kg)",
    linewidth=2,
    legend=:bottomright
)
Plots.savefig(plt_no_xticks, joinpath(@__DIR__, "etoh_sigmoid_no_xticks.svg"))

plt_di_Volo = Plots.plot(
    EtOH, [Parameters.sigmoidal_function.(EtOH, 0.0, 1.0), 1.0 ./ (1.0 .+ exp.(-(EtOH .- 0.8) ./ 0.1))];
    label=[latexstring("normalized ", L"g_h,\, g_\textrm{GIRK},\, g_\textrm{AMPA}") latexstring("normalized ", L"g_\textrm{GABA}")],
    xlabel="EtOH concentration (g/kg)",
    linewidth=2,
    legend=:bottomright
)
Plots.savefig(plt_di_Volo, joinpath(@__DIR__, "etoh_sigmoid_di_Volo.svg"))

plt_changed_sigmoid = Plots.plot(
    EtOH, [Parameters.denormalized_sigmoid_1.(EtOH, 0.0, 1.0), Parameters.denormalized_sigmoid_2.(EtOH, 0.0, 1.0)];
    label=[latexstring("normalized ", L"g_h,\, g_\textrm{GIRK},\, g_\textrm{AMPA}") latexstring("normalized ", L"g_\textrm{GABA}")],
    xlabel="EtOH concentration (g/kg)",
    linewidth=2,
    legend=:bottomright
)
Plots.savefig(plt_changed_sigmoid, joinpath(@__DIR__, "etoh_sigmoid_changed_sigmoid.svg"))