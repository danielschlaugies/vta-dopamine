#set document(title: "Implementation of VTA Dopamine Model",
author: "Daniel Schlaugies")

#set heading(numbering: "1.")
// #set cite(style: "alphanumeric")

#outline()

= Implementation Roadmap

== Read and Understand Paper
Gain general overview of the model, its parameters, their dependence on EtOH concentration etc.
Extract implementation details.

== Single Neuron Implementation
=== DA Neuron, only Intrinsic Current
Intrinsic pacemaking activity between $1$ and $4 "Hz"$.
Voltage of DA neuron depends on eight intrinsic currents.
Leak conductance $g_l$ assigned randomly (we assume uniformly) in range of $0.13$ to $0.23 "mS"/"cm"^2$.

=== GABA Neuron, only Intrinsic Current plus constant external Current
Firing rate mean broad within range of $19 "Hz"$.
Differences are modelled by changing leak conductance, i.e. setting
$ g_lg = 0.05 + 0.05 * (r - 0.5), $
where we assume $r ~ cal(U)(0, 1)$.

=== GABA Neuron, with Glutamatergic Input

=== Glu Input Neurons

== Synaptic Inputs
generate spiking times with `glu_spikes` function and set cumulative signal in `DynamicModelState` accordingly by using `PresetTimeCallback`s

== Small Circuit without EtOH

== Include Dopamine
use `VectorContinuousCallback` to detect spiking DA neurons and add to $dif "DA"_i / dif t$, in @Morozova2016 $"DA"_max = 0.1 mu"M"$

== EtOH Mechanisms

== Scale Network


= Progress
#figure(
  table(
    columns: 2,
    table.header[*Date*][*Description*],
    datetime(day: 3, month: 7, year: 2026).display(), [Generate Glu Poisson spike trains depending on Glu firing rate and synchrony share\ using NumPy, feed to brian2\ reproduces Figure 1 (B) of @diVolo2019],
    datetime(day: 6, month: 7, year: 2026).display(), [Installed Matlab, configured matlab-mex to use gcc-12\ Compiled @MorozovaMatlab2016 and ran it\ Implemented single DA neuron as in @Morozova2016 with only intrinsic currents (and $I_"Na", I_h$) in Julia, the implementation is based on @MorozovaMatlab2016],
    datetime(day: 7, month: 7, year: 2026).display(), [Implemented DA neuron with only intrinsic currents as in appendix of @diVolo2019, however with opposite sign of $V$ in $alpha_m, beta_m, alpha_h$ and $beta_h$\ DA neuron seems to only work when $g_l$ is in range $[0.13, 0.22]$, but not with $g_l = 0.23$\ Added initial version of GABA network with electric coupling],
    datetime(day: 8, month: 7, year: 2026).display(), [Refactored glue spike time generation to Julia code, added method to sample Poisson point process\ started to reproduce Figure 1 (B) (in Julia) of @diVolo2019],
    datetime(day: 9, month: 7, year: 2026).display(), [Wrote letter of motivation for the internship],
    datetime(day: 10, month: 7, year: 2026).display(), [Completely reproduced Figure 1 B of @Morozova2016 in Julia,\ coded parameters module],
    datetime(day: 13, month: 7, year: 2026).display(), [started work on equations module which gathers complete model]
  )
) <progress>

= Theory and Implementation Details


#bibliography("bibliography.bib", full: true)