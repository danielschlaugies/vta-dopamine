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
=== DA Neurons
Intrinsic pacemaking activity between $1$ and $4 "Hz"$.
Voltage of DA neuron depends on eight intrinsic currents.
Leak conductance $g_l$ assigned randomly (we assume uniformly) in range of $0.13$ to $0.23 "mS"/"cm"^2$.

=== GABA Neurons
Firing rate mean broad within range of $19 "Hz"$.
Differences are modelled by changing leak conductance, i.e. setting
$ g_lg = 0.05 + 0.05 * (r - 0.5), $
where we assume $r ~ cal(U)(0, 1)$.

=== Glu Input Neurons

== Synaptic Inputs

== Small Circuit without EtOH

== Include Dopamine

== EtOH Mechanisms

== Scale Network


= Progress
#figure(
  table(
    columns: 2,
    table.header[*Date*][*Description*],
    datetime(day: 3, month: 7, year: 2026).display(), [Generate Glu Poisson spike trains depending on Glu firing rate and synchrony share\ using NumPy, feed to brian2\ reproduces Figure 1 (B) of @diVolo2019],
    datetime(day: 6, month: 7, year: 2026).display(), [Installed Matlab, configured matlab-mex to use gcc-12\ Compiled @MorozovaMatlab2016 and ran it\ Implemented single DA neuron as in @Morozova2016 with only intrinsic currents (and $I_"Na", I_h$) in Julia, the implementation is based on @MorozovaMatlab2016]
  )
) <progress>

= Theory and Implementation Details


#bibliography("bibliography.bib", full: true)