import Plots
import CSV
import DataFrames

using LaTeXStrings

ENV["QT_QPA_PLATFORM"] = "xcb"

# values extracted using WebPlotDigitizer from Di Volo et al. 2019, Figure 6A
di_volo_data = CSV.read(joinpath(@__DIR__, "Dataset_fig_6_A_original.csv"), DataFrames.DataFrame)

my_data = CSV.read(joinpath(@__DIR__, "figure_6_A_data.csv"), DataFrames.DataFrame)

plt = Plots.plot(di_volo_data.EtOH, di_volo_data.DA, xlabel = "EtOH concentration (g/kg)", ylabel = latexstring("Mean Dopamine ",  L"(\mu \textrm{M})"), label = "di Volo et al. 2019", legend=:topright, linewidth = 2)


Plots.plot!(plt, my_data.EtOH, my_data.MeanDopamine, label = "own implementation", linewidth = 2)


Plots.savefig(plt, joinpath(@__DIR__, "figure_6_A_comparison.svg"))