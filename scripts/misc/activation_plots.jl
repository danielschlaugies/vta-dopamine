import Plots

ENV["QT_QPA_PLATFORM"] = "xcb"

const eps = 1e-5

### DA equations as reported in appendix
function alpha_m(v)
    if abs(v + 25.0) > eps
        return 0.1 * (v + 25.0) / (exp((v + 25.0) / 10) - 1.0)
    else
        return 0.1 * eps / (exp(eps / 10) - 1.0)
    end
end

beta_m(v) = 4.0 * exp(v / 18.0)
m_steady(v) = alpha_m(v) / (alpha_m(v) + beta_m(v))

alpha_h(v) = 0.07 * exp(v / 20.0)
beta_h(v) = 1.0 / (exp((v + 30.0) / 10.0) + 1)
h_steady(v) = alpha_h(v) / (alpha_h(v) + beta_h(v))


v = LinRange(-100.0, 100.0, 1000)
p1 = Plots.plot(
    v, m_steady.(v) .^ 3;
    label="original DA m_inf^3",
    xlabel="Voltage (mV)",
    linewidth=2,
    legend =:bottomright
)

Plots.plot!(p1, v, h_steady.(v); label="original DA h_inf", linewidth=2)
# plot!(V, m .^ 3 .* h; label="m³h", linewidth=2)


### GABA equations
function GABA_alpha_m(v)
    if abs(v + 30.0) > eps
        return 0.1 * (v + 30.0) / (1.0 - exp(-(v + 30.0) / 10))
    else
        return 0.1 * eps / (1.0 - exp(-(eps) / 10))
    end
end
GABA_beta_m(v) = 4.0 * exp(-(v + 55.0) / 18.0)
GABA_m_steady(v) = GABA_alpha_m(v) / (GABA_alpha_m(v) + GABA_beta_m(v))

GABA_alpha_h(v) = 0.01 * exp(-(v + 47.0) / 18.0)
GABA_beta_h(v) = 1.0 / (1.0 + exp(-(v + 23.0) / 10.0))
GABA_h_steady(v) = GABA_alpha_h(v) / (GABA_alpha_h(v) + GABA_beta_h(v))

p2 = Plots.plot(
    v, GABA_m_steady.(v) .^ 3;
    label="GABA m_inf^3",
    xlabel="Voltage (mV)",
    linewidth=2,
    legend=:bottomright
)

Plots.plot!(p2, v, GABA_h_steady.(v); label="GABA h_inf", linewidth=2)


### flipped DA equations
function flipped_alpha_m(v)
    if abs(v + 25.0) > eps
        return -0.1 * (v + 25.0) / (exp(-(v + 25.0) / 10) - 1.0)
    else
        return -0.1 * eps / (exp(-eps / 10) - 1.0)
    end
end

flipped_beta_m(v) = 4.0 * exp(-v / 18.0)
flipped_m_steady(v) = flipped_alpha_m(v) / (flipped_alpha_m(v) + flipped_beta_m(v))

flipped_alpha_h(v) = 0.07 * exp(-v / 20.0)
flipped_beta_h(v) = 1.0 / (exp(-(v + 30.0) / 10.0) + 1)
flipped_h_steady(v) = flipped_alpha_h(v) / (flipped_alpha_h(v) + flipped_beta_h(v))

p3 = Plots.plot(
    v, flipped_m_steady.(v) .^ 3;
    label="flipped DA m_inf^3",
    xlabel="Voltage (mV)",
    linewidth=2,
    legend=:bottomright
)

Plots.plot!(p3, v, flipped_h_steady.(v); label="flipped DA h_inf", linewidth=2)


### DA equations from implementation of Morozova 2016
# which in turn are similar to Ha & Kuznetsov 2013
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
morozova_m_steady(v) = morozova_alpha_m(v) / (morozova_alpha_m(v) + morozova_beta_m(v))

const th = 0.05
morozova_alpha_h(v) = 0.2 * th * exp(-(v + 47.0) / 18.0)
morozova_beta_h(v) = 25 * th / (1.0 + exp(-(v + 24.0) / 5.0))
morozova_h_steady(v) = morozova_alpha_h(v) / (morozova_alpha_h(v) + morozova_beta_h(v))


p4 = Plots.plot(
    v, morozova_m_steady.(v) .^ 3;
    label="Morozova DA m_inf^3",
    xlabel="Voltage (mV)",
    linewidth=2,
    legend=:bottomright
)

Plots.plot!(p4, v, morozova_h_steady.(v); label="Morozova DA h_inf", linewidth=2)

pp = Plots.plot(p1, p2, p3, p4; layout=(4, 1), link=:x)


# ppp = Plots.plot(v, morozova_m_steady.(v).^3 .* morozova_h_steady.(v))