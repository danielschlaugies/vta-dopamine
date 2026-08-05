using CSV
using DataFrames
using Plots
using ArgParse

ENV["QT_QPA_PLATFORM"] = "xcb"
gr()


function (@main)(args)
    s = ArgParseSettings()
    @add_arg_table s begin
        "--file", "-f"
            help = "Path to the CSV data file"
            arg_type = String
            required = true
    end

    parsed_args = parse_args(s)

    data_file = parsed_args["file"]

    plot_data(data_file)
    return 0
end

function plot_data(data_file::String)
    df = CSV.read(data_file, DataFrame)

    xcol = :glu_rate
    ycol = :synchrony
    z1col = :rate
    cv_col = :cv_isi
    swb_col = :swb

    rates = sort(unique(df[!, :glu_rate]))
    synchronies = sort(unique(df[!, :synchrony]))

    da_rate_at = Dict(
        (row[:glu_rate], row[:synchrony]) => Float64(row[:rate])
        for row in eachrow(df)
    )

    cv_isi_at = Dict(
        (row[:glu_rate], row[:synchrony]) => Float64(row[:cv_isi])
        for row in eachrow(df)
    )
    
    swb_at = Dict(
        (row[:glu_rate], row[:synchrony]) => Float64(row[:swb])
        for row in eachrow(df)
    )

    da_rate = [
        da_rate_at[(rate, synchrony)]
        for synchrony in synchronies, rate in rates
    ]

    b = [
        cv_isi_at[(rate, synchrony)] * swb_at[(rate, synchrony)]
        for synchrony in synchronies, rate in rates
    ]

    
    contour_levels = collect(range(0.0, 18.0; length=19))
    p = contourf(
        rates,
        synchronies,
        da_rate;

        c =:jet,
        levels = contour_levels,
        clims = (0.0, 18.0),

        xlabel="Glu rate (Hz)",
        ylabel="Synchronization",
        colorbar_title="DA rate (Hz)",
        
        colorbar_ticks=0.0:2.4:16.8,
        xticks=10:10:50,
        yticks=0.02:0.02:0.18,

        xlims=(minimum(rates), maximum(rates)),
        ylims=(minimum(synchronies), maximum(synchronies)),

        # grid=false,
        framestyle=:box,
        size=(760, 440),
        dpi=400,
        fontfamily ="sans-serif",
    )


    q = contourf(
        rates,
        synchronies,
        b;
        c =:jet,
        # levels = contour_levels,
        clims = (0.0, 1.0),

        xlabel="Glu rate (Hz)",
        ylabel="Synchronization",
        colorbar_title="B_CV",
        
        # colorbar_ticks=0.0:2.4:16.8,
        xticks=10:10:50,
        yticks=0.02:0.02:0.18,

        xlims=(minimum(rates), maximum(rates)),
        ylims=(minimum(synchronies), maximum(synchronies)),

        # grid=false,
        framestyle=:box,
        size=(760, 440),
        dpi=200,
        fontfamily ="sans-serif",
    )

    return p, q
end

