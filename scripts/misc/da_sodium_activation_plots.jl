import Plots
using LaTeXStrings

include("sodium_activation_comparison.jl")

ENV["QT_QPA_PLATFORM"] = "xcb"

const eps = 1e-5

### di Volo 
function di_volo_alpha_m(v)
    if abs(v + 25.0) > eps
        return 0.1 * (v + 25.0) / (exp((v + 25.0) / 10) - 1.0)
    else
        return 0.1 * eps / (exp(eps / 10) - 1.0)
    end
end
di_volo_beta_m(v) = 4.0 * exp(v / 18.0)

di_volo_alpha_h(v) = 0.07 * exp(v / 20.0)
di_volo_beta_h(v) = 1.0 / (exp((v + 30.0) / 10.0) + 1)

di_volo = plot_row("di Volo 2019", di_volo_alpha_m, di_volo_beta_m, di_volo_alpha_h, di_volo_beta_h)


### Ha 2013
function ha_alpha_m(v)
    if abs(v + 31.0) > eps
        return -0.32 * (v + 31.0) / (exp(-(v + 31.0) / 4) - 1.0)
    else
        return -0.32 * eps / (exp(-eps / 4) - 1.0)
    end
end

function ha_beta_m(v) 
    if abs(v + 4.0) > eps
        return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5) - 1.0)
    else
        return 0.28 * eps / (exp(eps / 5) - 1.0)
    end
end

ha_alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
ha_beta_h(v) = 0.01 / (1 + exp((v + 24) / 5))

ha = plot_row("Ha 2013", ha_alpha_m, ha_beta_m, ha_alpha_h, ha_beta_h)

### HA beta_h corrected
# e.g. in Kuznetsov 2006 alpha_m, beta_m, alpha_h are the same and beta_h has different sign in v term
ha_kuznetsov_2006_beta_h(v) = 0.01 / (1 + exp(-(v + 24) / 5))

ha_corrected = plot_row("Kuznetsov 2006 (Ha 2013 corrected)", ha_alpha_m, ha_beta_m, ha_alpha_h, ha_kuznetsov_2006_beta_h)


### Morozova 2016 in Matlab implementation
function morozova_alpha_m(v)
    if abs(v + 39.0) > eps
        return -0.32 * (v + 39.0) / (exp(-(v + 39.0) / 4.0) - 1.0)
    else
        return -0.32 * eps / (exp(-eps / 4.0) - 1.0)
    end
end
function morozova_beta_m(v)
    if abs(v + 4.0) > eps
        return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5.0) - 1.0)
    else
        return 0.28 * eps / (exp(eps / 5.0) - 1.0)
    end
end
morozova_alpha_h(v) = 0.2 * 0.05 * exp(-(v + 47.0) / 18.0)
morozova_beta_h(v) = 25 * 0.05 / (1.0 + exp(-(v + 24.0) / 5.0))

morozova = plot_row(
    "Morozova 2016",
    morozova_alpha_m,
    morozova_beta_m,
    morozova_alpha_h,
    morozova_beta_h;
    show_xlabel=true,
)


### Complete plot
plt = Plots.plot(
    di_volo,
    ha,
    ha_corrected,
    morozova;
    layout=(4, 1),
    link=:x,
    size=(1500, 1250),
    # plot_title="Comparison of dopamine-neuron sodium-channel gating formulations",
    # plot_titlelocation=:center,
    # plot_titlefontsize=18,
    top_margin=4Plots.mm,
)

Plots.savefig(plt, joinpath(@__DIR__, "da_sodium_activation_comparison.png"))