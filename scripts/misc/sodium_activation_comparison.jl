function plot_row(title::String, alpha_m::Function, beta_m::Function, alpha_h::Function, beta_h::Function)

    v = LinRange(-100.0, 100.0, 1000)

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