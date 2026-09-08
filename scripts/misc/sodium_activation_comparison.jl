using LaTeXStrings

function plot_row(
    title::String,
    alpha_m::Function,
    beta_m::Function,
    alpha_h::Function,
    beta_h::Function;
    show_xlabel::Bool=false,
)

    v = LinRange(-100.0, 100.0, 1000)

    m_steady = @. alpha_m(v) / (alpha_m(v) + beta_m(v))
    h_steady = @. alpha_h(v) / (alpha_h(v) + beta_h(v))

    tau_m = @. 1.0 / (alpha_m(v) + beta_m(v))
    tau_h = @. 1.0 / (alpha_h(v) + beta_h(v))

    xlabel = show_xlabel ? "Membrane potential (mV)" : ""
    xticks = show_xlabel ? :auto : ([-100.0, -50.0, 0.0, 50.0, 100.0], fill("", 5))

    common_style = (
        linewidth=2.5,
        legend=:topright,
        xticks,
        gridalpha=0.18,
        framestyle=:box,
        tickfontsize=8,
        guidefontsize=12,
        legendfontsize=12,
        foreground_color_legend=nothing,
        background_color_legend=:transparent,
    )

    plot_m_steady = Plots.plot(
        v, m_steady;
        common_style...,
        label=L"m_\infty",
        xlabel,
        # ylabel="Steady-state value",
        title,
        titlelocation=:left,
        titlefontsize=11,
    )

    plot_h_steady = Plots.plot(
        v, h_steady;
        common_style...,
        label=L"h_\infty",
        xlabel,
    )

    plot_tau_m = Plots.plot(
        v, tau_m;
        common_style...,
        label=L"\tau_m",
        xlabel,
        ylabel=L"\tau_m\;(\mathrm{ms})",
    )

    plot_tau_h = Plots.plot(
        v, tau_h;
        common_style...,
        label=L"\tau_h",
        xlabel,
        ylabel=L"\tau_h\;(\mathrm{ms})",
    ) 

    plot_activation = Plots.plot(
        v, m_steady .^ 3 .* h_steady;
        common_style...,
        label=L"m_\infty^3 h_\infty",
        xlabel,
    )

    return Plots.plot(
        plot_m_steady,
        plot_h_steady,
        plot_tau_m,
        plot_tau_h,
        plot_activation;
        layout=(1, 5),
        size=(1500, 300),
        left_margin=4Plots.mm,
        bottom_margin=show_xlabel ? 5Plots.mm : 1Plots.mm,
    )
end
