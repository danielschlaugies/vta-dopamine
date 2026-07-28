import Plots
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"


v = LinRange(-100.0, 100.0, 1000)

original = @. (Equations.DA.alpha_c(v)^4 / (Equations.DA.alpha_c(v)^4 + Equations.DA.beta_c(v)^4))
morozova_implementation = @. (Equations.DA.alpha_c(v) / (Equations.DA.alpha_c(v) + Equations.DA.beta_c(v)))

plot_original = Plots.plot(v, [original, morozova_implementation], label=["di Volo supplementary material" "Morozova implementation"], title="Ca gating comparison", xlabel="Voltage (mV)", linewidth=2, legend=:bottomright)
