import Plots
include("sodium_activation_comparison.jl")

ENV["QT_QPA_PLATFORM"] = "xcb"

const eps = 1e-5

function di_volo_alpha_m(v)
    if abs(v + 30.0) > eps
        return 0.1 * (v + 30.0) / (1 - exp(-(v + 30.0) / 10))
    else
        return 0.1 * eps / (1 - exp(-eps / 10))
    end
end
di_volo_beta_m(v) = 4.0 * exp(-(v + 55.0) / 18.0)
di_volo_alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
di_volo_beta_h(v) = 1.0 / (1 + exp(-(v + 23.0) / 10.0))
di_volo = plot_row("di Volo 2019", di_volo_alpha_m, di_volo_beta_m, di_volo_alpha_h, di_volo_beta_h)



function wang_alpha_m(v)
    if abs(v + 35.0) > eps
        return -0.1 * (v + 35.0) / (exp(-(v + 35.0) / 10.0) - 1.0)
    else
        return -0.1 * eps / (exp(-eps / 10.0) - 1.0)
    end
end
wang_beta_m(v) = 4.0 * exp(-(v + 60.0) / 18.0)
wang_alpha_h(v) = 5.0 * 0.07 * exp(-(v + 58.0) / 20.0)
wang_beta_h(v) = 5.0 * 1.0 / (exp(-(v + 28.0) / 10.0) + 1.0)
wang = plot_row("Wang 1996", wang_alpha_m, wang_beta_m, wang_alpha_h, wang_beta_h)


function morozova_alpha_m(v)
    if abs(v + 30.0) > eps
        return 0.1 * (v + 30.0) / (1.0 - exp(-(v + 30.0) / 10.0))
    else
        return 0.1 * eps / (1.0 - exp(-eps / 10.0))
    end
end
morozova_beta_m(v) = 4.0 * exp(-(v + 55.0) / 18.0)
morozova_alpha_h(v) = 5.0 * 0.07 * exp(-(v + 53.0) / 20.0)
morozova_beta_h(v) = 5.0 * 1.0 / (1.0 + exp(-(v + 23.0) / 10.0))
morozova = plot_row("Morozova 2016", morozova_alpha_m, morozova_beta_m, morozova_alpha_h, morozova_beta_h, show_xlabel=true)

plt = Plots.plot(di_volo, wang, morozova; layout=(3, 1), size=(1500, 900), link =:x)
Plots.savefig(plt, joinpath(@__DIR__, "gaba_sodium_activation_comparison.png"))