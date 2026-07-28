using CSV
using DataFrames
using Plots

ENV["QT_QPA_PLATFORM"] = "xcb"
gr()

csv_file = "data.csv"
xcol = :glu_rate
ycol = :synchrony
z1col = :rate
cv_col = :cv_isi
swb_col = :swb

df = CSV.read(csv_file, DataFrame)

rates = sort(unique(df[!, xcol]))
synchronies = sort(unique(df[!, ycol]))

da_rate_at = Dict(
    (row[xcol], row[ycol]) => Float64(row[z1col])
    for row in eachrow(df)
)

cv_isi_at = Dict(
    (row[xcol], row[ycol]) => Float64(row[cv_col])
    for row in eachrow(df)
)
swb_at = Dict(
    (row[xcol], row[ycol]) => Float64(row[swb_col])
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

display(p)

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

display(p)