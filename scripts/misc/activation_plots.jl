import Plots

ENV["QT_QPA_PLATFORM"] = "xcb"


v = LinRange(-100.0, 100.0, 1000)

function plot_row(title::String, alpha_m::Function, beta_m::Function, alpha_h::Function, beta_h::Function)
    m_steady = @. alpha_m(v) / (alpha_m(v) + beta_m(v))
    h_steady = @. alpha_h(v) / (alpha_h(v) + beta_h(v))

    tau_m = @. 1.0 / (alpha_m(v) + beta_m(v))
    tau_h = @. 1.0 / (alpha_h(v) + beta_h(v))

    plot_m_steady = Plots.plot(
        v, m_steady;
        label="m_inf",
        xlabel="Voltage (mV)",
        linewidth=2,
        legend =:bottomright
    )

    plot_h_steady = Plots.plot(
        v, h_steady;
        label="h_inf",
        xlabel="Voltage (mV)",
        linewidth=2,
        legend =:bottomright
    )

    plot_tau_m = Plots.plot(
        v, tau_m;
        label="tau_m",
        xlabel="Voltage (mV)",
        linewidth=2,
        legend =:bottomright
    )

    plot_tau_h = Plots.plot(
        v, tau_h;
        label="tau_h",
        xlabel="Voltage (mV)",
        linewidth=2,
        legend =:bottomright
    ) 

    plot_activation = Plots.plot(
        v, m_steady .^ 3 .* h_steady;
        label="m_inf^3 * h_inf",
        xlabel="Voltage (mV)",
        linewidth=2,
    )

    row = Plots.plot(plot_m_steady, plot_h_steady, plot_tau_m, plot_tau_h, plot_activation; layout=(1, 5), size=(1500, 300), xlabel="Voltage (mV)", plot_title = title, plot_titlelocation = :right)

end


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

morozova = plot_row("Morozova 2016", morozova_alpha_m, morozova_beta_m, morozova_alpha_h, morozova_beta_h)


### Complete plot
plt = Plots.plot(di_volo, ha, ha_corrected, morozova; layout=(4, 1), size=(1500, 1200), plot_title ="Comparison of sodium current activations")

# ### GABA equations
# function GABA_alpha_m(v)
#     if abs(v + 30.0) > eps
#         return 0.1 * (v + 30.0) / (1.0 - exp(-(v + 30.0) / 10))
#     else
#         return 0.1 * eps / (1.0 - exp(-(eps) / 10))
#     end
# end
# GABA_beta_m(v) = 4.0 * exp(-(v + 55.0) / 18.0)
# GABA_m_steady(v) = GABA_alpha_m(v) / (GABA_alpha_m(v) + GABA_beta_m(v))

# GABA_alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
# GABA_beta_h(v) = 1.0 / (1.0 + exp(-(v + 23.0) / 10.0))
# GABA_h_steady(v) = GABA_alpha_h(v) / (GABA_alpha_h(v) + GABA_beta_h(v))

# p2 = Plots.plot(
#     v, GABA_m_steady.(v) .^ 3;
#     label="GABA m_inf^3",
#     xlabel="Voltage (mV)",
#     linewidth=2,
#     legend=:bottomright
# )

# Plots.plot!(p2, v, GABA_h_steady.(v); label="GABA h_inf", linewidth=2)


# ### flipped DA equations
# function flipped_alpha_m(v)
#     if abs(v + 25.0) > eps
#         return -0.1 * (v + 25.0) / (exp(-(v + 25.0) / 10) - 1.0)
#     else
#         return -0.1 * eps / (exp(-eps / 10) - 1.0)
#     end
# end

# flipped_beta_m(v) = 4.0 * exp(-v / 18.0)
# flipped_m_steady(v) = flipped_alpha_m(v) / (flipped_alpha_m(v) + flipped_beta_m(v))

# flipped_alpha_h(v) = 0.07 * exp(-v / 20.0)
# flipped_beta_h(v) = 1.0 / (exp(-(v + 30.0) / 10.0) + 1)
# flipped_h_steady(v) = flipped_alpha_h(v) / (flipped_alpha_h(v) + flipped_beta_h(v))

# p3 = Plots.plot(
#     v, flipped_m_steady.(v) .^ 3;
#     label="flipped DA m_inf^3",
#     xlabel="Voltage (mV)",
#     linewidth=2,
#     legend=:bottomright
# )

# Plots.plot!(p3, v, flipped_h_steady.(v); label="flipped DA h_inf", linewidth=2)


# ### DA equations from implementation of Morozova 2016
# # which in turn are similar to Ha & Kuznetsov 2013
# function morozova_alpha_m(v)
#     if abs(v + 39.0) > eps
#         return -0.32 * (v + 39.0) / (exp(-(v + 39.0) / 4.0) - 1.0)
#     else
#         return -0.32 * eps / (exp(-eps / 4.0) - 1.0)
#     end
# end
# function morozova_beta_m(v)
#     if abs(v + 4.0) > eps
#         return 0.28 * (v + 4.0) / (exp((v + 4.0) / 5.0) - 1.0)
#     else
#         return 0.28 * eps / (exp(eps / 5.0) - 1.0)
#     end
# end
# morozova_m_steady(v) = morozova_alpha_m(v) / (morozova_alpha_m(v) + morozova_beta_m(v))

# const th = 0.05
# morozova_alpha_h(v) = 0.2 * th * exp(-(v + 47.0) / 18.0)
# morozova_beta_h(v) = 25 * th / (1.0 + exp(-(v + 24.0) / 5.0))
# morozova_h_steady(v) = morozova_alpha_h(v) / (morozova_alpha_h(v) + morozova_beta_h(v))


# p4 = Plots.plot(
#     v, morozova_m_steady.(v) .^ 3;
#     label="Morozova DA m_inf^3",
#     xlabel="Voltage (mV)",
#     linewidth=2,
#     legend=:bottomright
# )

# Plots.plot!(p4, v, morozova_h_steady.(v); label="Morozova DA h_inf", linewidth=2)

# pp = Plots.plot(p1, p2, p3, p4; layout=(4, 1), link=:x)


# # ppp = Plots.plot(v, morozova_m_steady.(v).^3 .* morozova_h_steady.(v))