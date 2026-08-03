import Plots
using VTADopamine

ENV["QT_QPA_PLATFORM"] = "xcb"

q = 1.0:15.0
j_q = Parameters.j_sigmoid.(q)

Plots.scatter(q, j_q, label="j(Q)", xlabel="cumulative signal Q")