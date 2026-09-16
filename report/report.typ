#set document(title: "Implementation of VTA Dopamine Model", author: "Daniel Schlaugies")


#set page(numbering: "1")
#set par(justify: true)
#set heading(numbering: "1.")
#set math.equation(numbering: "(1)")
#show title: set align(center)

#show figure.where(kind: table): set block(breakable: true)

#title()
#align(center)[Daniel Schlaugies]

This document serves as a supplement to the implementation of the paper
#block([
  #set par(hanging-indent: 1.5em)
  #cite(<diVolo2019>, form: "full")
])
In particular a full specification of the implemented model is given as well as an overview and explanations of parts that differ from the original di Volo model.
The circuit model of the VTA presented in the di Volo paper @diVolo2019 is largely based on a model presented in @Morozova2016.
A Matlab / C++ - MEX implementation of parts of @Morozova2016 is available in @MorozovaMatlab2016.
We frequently consulted this implementation whenever details were not clear from di Volo @diVolo2019 directly and also used it as a reference.

di Volo et al.'s model consists of a circuit of DA and GABA neurons, where DA neurons also receive inputs from the GABA population.
Additionally they incorporate glutamatergic input to both DA and GABA neurons.
Dopamine release is simulated to occur whenever membrane potential of a DA neurons spikes and subsequent dopamine reuptake is described to follow Michaelis-Menten kinetics.
Lastly, effects of ethanol concentration are taken into account by modulating certain conductances in the model.

#outline()

= Complete Specification of the Dynamical System
This section defines the implemented dynamical system.
Time is given in milliseconds, membrane potentials in millivolts, conductances in $"mS"/"cm"^2$ and membrane capacitance in $(mu"F")/"cm"^2$.
All membrane currents follow the inward-positive convention given in @general-current.

That is, all occurring currents, except from electric coupling between GABA neurons, are of the form
$ I_x = overline(g)_x a_x (E_x - v), $
<general-current>
where the index $x$ refers to the type of current.
In @general-current, $overline(g)_x$ denotes the maximal conductance of the channel and has unit $frac("mS", "cm"^2, style: "horizontal")$.
$a_x$ is a dimensionless #quote(block: false)[gating function] with values between zero and one.
The value $E_x$ is called #quote(block: false)[reversal potential] and is the membrane potential where the net flow through the channel is zero, respectively the value where direction of ion current reverses.
Reversal potentials are given in $"mV"$.

For this model, all maximal conductances as well as reversal potentials are assumed to be constant.
In contrast, gating functions can depend on voltage, and thus transitively also on time, ion concentrations, ethanol concentration and other factors.

As can be deduced from the units, @general-current does not specify a current,
but rather a current density and similarly conductance densities are given instead of conductances.

== Populations, States and Coupling
There are $N_"DA" = 100$ dopaminergic neurons and $N_"GABA" = 50$ GABAergic neurons.
The time-dependent state of the $i$-th DA neuron is given as
$
  bold(x)_i^"DA" = (v_i, ["Ca"^(2+)]_i, h_i, q_i, ["DA"]_i), quad i = 1, dots, N_"DA",
$
where $v_i$ denotes membrane potential, $["Ca"^(2+)]_i$ calcium concentration, $h_i$ is an activation variable for sodium current, $q_i$ is the activation variable for the HCN-channel and $["DA"]_i$ denotes dopamine concentration.

Similarly, the time-dependent state of the $i$-th GABAergic neuron is represented by the vector
$
  bold(x)_i^"G" = (v_i^"G", n_i, h_i^"G", "GABA"_i), quad i = 1, dots, N_"GABA",
$
where $v_i^"G"$ is the membrane potential on the $i$-th GABA neuron, $n_i$ is the activation variable for the potassium-channel, $h_i^"G"$ is an activation variable used in the sodium channel and $"GABA"_i$ can be considered as the synaptic output of the $i$-th GABA neuron.

Each DA neuron receives inhibitory input from a randomly initialised but then fixed set $cal(C)_i$ of ten different GABA neurons.
This input is given as
$
  overline(z)_i (t) = 1 / 10 sum_(j in cal(C)_i) "GABA"_j (t), quad bar(cal(C)_i) = 10, med cal(C)_i subset {1, dots, N_"GABA"}.
$
Lastly, the average membrane potential of the GABA population is defined as
$
  overline(V)^"G" = 1 / N_"GABA" sum_(i = 1)^(N_"GABA") v_i^"G".
$

These population sizes follow @diVolo2019.
The population average, however, is used in the electrical coupling between GABA neurons and as such is not directly clear from @diVolo2019.
Nevertheless, not taking the average has the effect that the whole GABA population appears to be synchronous and thus acts as effectively only one GABA neuron.
Addionally, in the implementation of @Morozova2020, the average over the GABA population is taken as well in the formulation of electrical coupling.

== Glutamatergic Input and Synaptic State
Glutamatergic input is generated for $50$ afferents.
Let $t_(k, l)$ denote the spike times of the $k$-th afferent.
The corresponding signal is increased by unit for one millisecond for each spike.
Hence writing $u_k (t)$ for the resulting signal, it holds
$
  u_k (t) = sum_l bb(1)_([t_(k, l), t_(k, l) + 1)) (t).
$
The cumulative signal of all $50$ afferents is then
$
  Q(t) = sum_(k = 1)^50 u_k (t).
$
// Note that this must not be confused with the equilibrium solution for the HCN activation variable which is denoted by the same symbol.
To model gating of AMPA and NMDA channels, the sigmoid
$
  j(t) = 1 / (1 + exp(-(Q(t) - 9) / 1.3))
$
is used.
The actual open probabilities of the synaptic channels are
$
  p_"AMPA" = s^"act,AMPA" s^"des,AMPA" quad "and" quad p_"NMDA" = s^"act,NMDA".
$
The activation and desensitization variables $s^"act,AMPA", s^"des,AMPA"$ and $s^"act,NMDA"$ are therefore also part of the state of the dynamical system.
These variables obey the following differential equations
$
  frac(dif s^"act,AMPA", dif t) & = (j(t) (1-s^"act,AMPA")) / tau_"act" - ((1-j(t)) s^"act,AMPA") / tau_"deact", \
  frac(dif s^"des,AMPA", dif t) & = ((1-j(t)) (1-s^"des,AMPA")) / tau_"desrel" - (j(t) s^"des,AMPA") / tau_"des", \
  frac(dif s^"act,NMDA", dif t) & = (j(t) (1-s^"act,NMDA")) / tau_"nact" - ((1-j(t)) s^"act,NMDA") / tau_"ndeact".
$

== Ethanol-Dependent Conductances
Ethanol concentration $["EtOH"]$ is given in $"g"/"kg"$, it affects the maximal conductances of the HCN, GIRK, AMPA DA and GABA channels.
The dependence is modelled as a sigmoid function, i.e.
$
  g_x (["EtOH"]) = P_0 (g_x) + (P_M (g_x) - P_0 (g_x)) / (1 + exp(-(["EtOH"] - c_a) / c_s)),
$
with $c_a = 1.2 "g"/"kg"$ for $x in {h, "GIRK", "AMPA (DA)"}$ and $c_a = 2.4 "g"/"kg"$ for $x = "GABA"$.
This deviates from what is stated in @diVolo2019, the reasoning for this choice however is given in @ethanol-effects.

== Dopaminergic Neurons
Membrane potential on DA neurons follows the differential equation
$
  c_m (dif v_i) / (dif t) & = I_("K",i)+I_("Ca",i)+I_("KCa",i)+I_("sNa",i)+I_("Na",i)
                            +I_(l,i)+I_("GIRK",i)+I_(h,i) \
                          & + med I_("AMPA",i)+I_("NMDA",i)+I_("GABA",i).
$
The first eight currents are instrinisc currents and the last three ones are synaptic currents.
The intrinsic currents are given as
$
     I_("K",i) & = overline(g)_"K" k(v_i)(E_"K"-v_i), \
    I_("Ca",i) & = overline(g)_"Ca" c(v_i)^4(E_"Ca"-v_i), \
   I_("KCa",i) & = overline(g)_"KCa" H(["Ca"^(2+)]_i)(E_"K"-v_i), \
   I_("sNa",i) & = overline(g)_"sNa" s(v_i)(E_"Na"-v_i), \
    I_("Na",i) & = overline(g)_"Na" m_infinity (v_i)^3 h_i(E_"Na"-v_i), \
       I_(l,i) & = g_(l,i)(E_l-v_i), \
  I_("GIRK",i) & = g_"GIRK" (["EtOH"])(E_"K"-v_i), \
       I_(h,i) & = g_h (["EtOH"])q_i (E_h-v_i).
$
The synaptic currents are given as
$
  I_("AMPA",i) & = g_"AMPA,DA" (["EtOH"]) p_"AMPA" (E_"AMPA"-v_i), \
  I_("NMDA",i) & = overline(g)_"NMDA,DA" B(v_i)p_"NMDA"
                 (E_"NMDA"-v_i), \
  I_("GABA",i) & = g_"GABA" (["EtOH"])overline(z)_i (E_"GABA"-v_i).
$

These equations largely follow @diVolo2019.
However the GIRK current $I_("GIRK", i)$ is modified, which is explained in @GIRK-current and activation of the sodium current is assumed to be instantaneous, details can be found in @sodium-current.
Addionally, the activation variable of the calcium current is raised to its fourth power, which differs from formulation of the di Volo model, i.e. see the appendix of @diVolo2019.
This is further elaborated on in @calcium-current.

=== Gatings and Rate Functions
The gating functions are
$
            k(v) & = 1/(1+exp(-(v+10)/7)), \
            c(v) & = (alpha_c (v))/(alpha_c (v)+beta_c (v)), \
  H(["Ca"^(2+)]) & = ["Ca"^(2+)]^4/(["Ca"^(2+)]^4+K_"Ca"^4), \
            s(v) & = 1/(1+exp(-(v+50)/5)), \
  m_infinity (v) & = (alpha_m (v))/(alpha_m (v)+beta_m (v)).
$

The corresponding activation and inactivation rates are given by
$
  alpha_c (v) & = (-0.0032(v+52))/(exp(-(v+52)/3)-1), \
   beta_c (v) & = 0.05 exp(-(v+57)/40), \
  alpha_m (v) & = (-0.32(v+39))/(exp(-(v+39)/4)-1), \
   beta_m (v) & = (0.28(v+4))/(exp((v+4)/5)-1), \
  alpha_h (v) & = 0.01 exp(-(v+47)/18), \
   beta_h (v) & = 1.25/(1+exp(-(v+24)/5)).
$
<DA-rates>
The activation and inactivation rates $alpha_c$ and $beta_c$ are not given in @diVolo2019 and were taken from @Morozova2016, respectively its implementation @MorozovaMatlab2016.
Furthermore, the rates $alpha_m, beta_m, alpha_h$ and $beta_h$ used in the sodium channel follow @Morozova2016 as well.
Again, the reasoning for this choice is given in @sodium-current.
=== Remaining DA Dynamics
$
  (dif ["Ca"^(2+)]_i) / (dif t) & = (2 beta)/r ((overline(g)_"Ca" c(v_i)^4+0.1g_(l,i))/(z F)
                                    (E_"Ca"-v_i)-P_"Ca" ["Ca"^(2+)]_i), \
              (dif h_i)/(dif t) & = alpha_h (v_i)(1-h_i)-beta_h (v_i)h_i, \
              (dif q_i)/(dif t) & = (q_infinity (v_i)-q_i)/(tau_q (v_i)), \
                 q_infinity (v) & = 1/(1+exp((v+70)/10)), \
                      tau_q (v) & = 550+1860 exp(-((v+83.6)/19.4)^2).
$
The dynamics for caclcium concentration and $h$ are as in @diVolo2019, however the actual rates $alpha_h$ and $beta_h$ deviate from @diVolo2019 and are explained in @sodium-current.
The choices for dynamics of $q$ are explained in @HCN-current.


=== Dopamine Release
Let $t_(s, i)$ be the times where the membrane potential of the $i$-th DA neuron spikes,
i.e. crosses $-40 "mV"$ upwards.
The dopamine dynamics for the $i$-th DA neuron are described by
$
  (dif ["DA"]_i) / (dif t) = ["DA"]_max sum_(t_(s, i)) delta(t - t_(s, i)) - (["DA"]_i V_max) / (K_m + ["DA"]_i)
$
The numerical value of $["DA"]_max$ is not explicitly given in @diVolo2019,
however in @Morozova2016 $["DA"]_max = 0.1 mu"M"$ is given and we hence use that value as well.

== GABA population
The GABA neurons are modelled to follow the Wang-Buszaki model, see #cite(<Wang1996>).
As such, the GABA neurons obey the the following differential equation
$
  c_m (dif v_i^"G")/(dif t)= I_("Na",i)^"G"+I_("K",i)^"G"+I_("L",i)^"G"
  +I_("el",i)^"G"+I_("NMDA",i)^"G"+I_("AMPA",i)^"G".
$

These currents are given by
$
    I_("Na",i)^"G" & = overline(g)_"Nag" m_infinity^"G" (v_i^"G")^3 h_i^"G"
                     (E_"Na"-v_i^"G"), \
     I_("K",i)^"G" & = overline(g)_"Kg" n_i^4(E_"K"-v_i^"G"), \
     I_("l",i)^"G" & = g_("lg",i)(E_"lg"-v_i^"G"), \
    I_("el",i)^"G" & = g_"el" (overline(V)^"G"-v_i^"G"), \
  I_("NMDA",i)^"G" & = overline(g)_"NMDA,GABA" B(v_i^"G")p_"NMDA" (E_"NMDA"-v_i^"G"), \
  I_("AMPA",i)^"G" & = overline(g)_"AMPA,GABA" p_"AMPA" (E_"AMPA"-v_i^"G").
$
Dynamics of the remaining state variables of GABA neurons are given by the following differential equations:
$
       (dif n_i)/(dif t) & = alpha_n (v_i^"G")(1-n_i)-beta_n (v_i^"G")n_i, \
   (dif h_i^"G")/(dif t) & = 5(alpha_h^"G" (v_i^"G")(1-h_i^"G")
                             -beta_h^"G" (v_i^"G")h_i^"G"), \
  (dif "GABA"_i)/(dif t) & = (g_"spike" (v_i^"G")(1-"GABA"_i))/tau_"gact"
                           -((1-g_"spike" (v_i^"G"))"GABA"_i)/tau_"gdeact".
$
This formulation follows @diVolo2019, with the exception of the additional factor of $5$ in the derivative of $h_i^"G"$.
See @GABA-neurons-correction for details.
The corresponding voltage-dependent rates are given by
$
  m_infinity^"G" (v) & = (alpha_m^"G" (v))/(alpha_m^"G" (v)+beta_m^"G" (v)), \
     alpha_m^"G" (v) & = (0.1(v+30))/(1-exp(-(v+30)/10)), \
      beta_m^"G" (v) & = 4 exp(-(v+55)/18), \
     alpha_h^"G" (v) & = 0.07 exp(-(v+53)/20), \
      beta_h^"G" (v) & = 1/(1+exp(-(v+23)/10)), \
         alpha_n (v) & = (0.01(v+29))/(1-exp(-(v+29)/10)), \
          beta_n (v) & = 0.0875 exp(-(v+39)/80), \
       g_"spike" (v) & = 1/(1+exp(-v/2)).
$
Similarly, these rates, with the exception of $alpha_h^"G"$, are given in @diVolo2019.

== Magnesium Dependence of NMDA Conductance
$
  B(v)=1/(1+0.1["Mg"^(2+)]exp(-m_e v)).
$

= Model Parameters
#figure(
  text(size: 8pt)[
    #table(
      columns: (1.25fr, 4fr, 1.25fr),
      inset: (x: 5pt, y: 2.5pt),
      align: (x, y) => if x == 2 { right + horizon } else { left + horizon },
      stroke: (x, y) => {
        if y == 0 {
          (bottom: 0.8pt)
        } else {
          (bottom: 0.25pt + luma(215))
        }
      },
      fill: (x, y) => {
        if y == 0 {
          luma(232)
        } else if calc.even(y) {
          luma(248)
        }
      },

      table.header[*Parameter*][*Description*][*Value*],

      table.cell(
        colspan: 3,
        fill: luma(225),
        inset: (x: 5pt, y: 3pt),
      )[*Membrane capacitance and conductances*],

      [$c_m$], [Membrane capacitance of DA and GABA neurons], [$1 "µF"/"cm"^2$],
      [$overline(g)_K$], [Maximal potassium conductance on DA neuron], [$1 "mS"/"cm"^2$],
      [$overline(g)_"Ca"$],
      [Maximal calcium conductance on DA neuron],
      [
        $2.5 "mS"/"cm"^2$
      ],
      [$overline(g)_"KCa"$],
      [
        Maximal calcium-dependent potassium conductance on DA neuron
      ],
      [
        $7.8 "mS"/"cm"^2$
      ],
      [$overline(g)_"sNa"$],
      [
        Maximal subthreshold sodium conductance on DA neuron
      ],
      [
        $0.13 "mS"/"cm"^2$
      ],
      [$g_l$],
      [Leak conductances on DA neurons],
      [
        $cal(U)(0.13, 0.23) "mS"/"cm"^2$
      ],
      [$g_(l g)$],
      [Leak conductances on GABA neurons],
      [
        $cal(U)(0.025, 0.075) "mS"/"cm"^2$
      ],
      [$overline(g)_"Na"$],
      [Maximal sodium conductance on DA neuron],
      [
        $50 "mS"/"cm"^2$
      ],
      [$overline(g)_"Nag"$],
      [Maximal sodium conductance on GABA neuron],
      [
        $22 "mS"/"cm"^2$
      ],
      [$overline(g)_"Kg"$],
      [Maximal potassium conductance on GABA neuron],
      [
        $7 "mS"/"cm"^2$
      ],
      [$overline(g)_"AMPA,GABA"$],
      [AMPA conductance on GABA neurons],
      [
        $0.8 "mS"/"cm"^2$
      ],
      [$overline(g)_"NMDA,GABA"$],
      [NMDA conductance on GABA neurons],
      [
        $0.5 "mS"/"cm"^2$
      ],
      [$g_"el"$],
      [Gap-junction coupling between GABA neurons],
      [
        $0.02 "mS"/"cm"^2$
      ],
      [$overline(g)_"NMDA,DA"$],
      [Maximal NMDA conductance on DA neuron],
      [
        $18 "mS"/"cm"^2$
      ],

      table.cell(
        colspan: 3,
        fill: luma(225),
        inset: (x: 5pt, y: 3pt),
      )[*Reversal potentials*],

      [$E_h$], [HCN reversal potential on DA neuron], [$-20 "mV"$],
      [$E_K$],
      [Potassium reversal potential on DA and GABA neurons],
      [
        $-90 "mV"$
      ],
      [$E_"Ca"$], [Calcium reversal potential on DA neuron], [$50 "mV"$],
      [$E_"Na"$],
      [Sodium reversal potential on DA and GABA neurons],
      [
        $55 "mV"$
      ],
      [$E_l$], [Leak reversal potential on DA neuron], [$-35 "mV"$],
      [$E_"lg"$], [Leak reversal potential on GABA neuron], [$-51 "mV"$],
      [$E_"NMDA"$],
      [NMDA reversal potential on DA and GABA neurons],
      [
        $0 "mV"$
      ],
      [$E_"AMPA"$],
      [AMPA reversal potential on DA and GABA neurons],
      [
        $0 "mV"$
      ],
      [$E_"GABA"$], [GABA reversal potential on DA neuron], [$-90 "mV"$],

      table.cell(
        colspan: 3,
        fill: luma(225),
        inset: (x: 5pt, y: 3pt),
      )[*Synaptic time constants*],

      [$tau_"act"$],
      [AMPA receptor activation time on DA and GABA neurons],
      [
        $1 "ms"$
      ],
      [$tau_"deact"$],
      [
        AMPA receptor deactivation time on DA and GABA neurons
      ],
      [
        $1.6 "ms"$
      ],
      [$tau_"des"$], [AMPA receptor desensitization time], [$6.1 "ms"$],
      [$tau_"desrel"$],
      [AMPA receptor release from desensitization time],
      [
        $40 "ms"$
      ],
      [$tau_"nact"$],
      [NMDA receptor activation time on DA and GABA neurons],
      [
        $7 "ms"$
      ],
      [$tau_"ndeact"$],
      [
        NMDA receptor deactivation time on DA and GABA neurons
      ],
      [
        $170 "ms"$
      ],
      [$tau_"gact"$],
      [GABA receptor activation time on DA and GABA neurons],
      [
        $0.08 "ms"$
      ],
      [$tau_"gdeact"$],
      [
        GABA receptor deactivation time on DA and GABA neurons
      ],
      [
        $10 "ms"$
      ],

      table.cell(
        colspan: 3,
        fill: luma(225),
        inset: (x: 5pt, y: 3pt),
      )[*Ethanol-modulated conductance limits*],

      [$P_0 (g_h)$],
      [HCN maximal conductance at zero EtOH concentration],
      [
        $0.2 "mS"/"cm"^2$
      ],
      [$P_M (g_h)$],
      [HCN maximal conductance at $3 "g"/"kg"$ EtOH],
      [
        $0.8 "mS"/"cm"^2$
      ],
      [$P_0 (g_"GIRK")$],
      [GIRK maximal conductance at zero EtOH concentration],
      [
        $0.08 "mS"/"cm"^2$
      ],
      [$P_M (g_"GIRK")$],
      [GIRK maximal conductance at $3 "g"/"kg"$ EtOH],
      [
        $0.1 "mS"/"cm"^2$
      ],
      [$P_0 (g_"AMPA,DA")$],
      [AMPA maximal conductance at zero EtOH concentration],
      [
        $3 "mS"/"cm"^2$
      ],
      [$P_M (g_"AMPA,DA")$],
      [AMPA maximal conductance at $3 "g"/"kg"$ EtOH],
      [
        $12 "mS"/"cm"^2$
      ],
      [$P_0 (g_"GABA")$],
      [GABA maximal conductance at zero EtOH concentration],
      [
        $1.2 "mS"/"cm"^2$
      ],
      [$P_M (g_"GABA")$],
      [GABA maximal conductance at $3 "g"/"kg"$ EtOH],
      [
        $4.8 "mS"/"cm"^2$
      ],

      table.cell(
        colspan: 3,
        fill: luma(225),
        inset: (x: 5pt, y: 3pt),
      )[*Additional Parameters and Constants*],
      [$N_"DA"$], [Number of dopaminergic neurons], [$100$],
      [$N_"GABA"$], [Number of GABAergic neurons], [$50$],
      [$["Mg"^(2+)]$], [Magnesium concentration], [$1.4 "mM"$],
      [$m_e$], [Slope of voltage dependent NMDA gating], [0.062],
      [$["DA"]_max$], [#text(red)[Released dopamine concentration per spike]], [$0.1 mu"M"$],
      [$V_max$], [Maximal rate of dopamine uptake], [$0.004 med mu"M"/"ms"$],
      [$K_m$], [Affinity of dopamine transporter], [$0.2 med mu"M"$],
      [$K_"Ca"$], [#text(red)[Dissociation constant for calcium dependent potassium channel]], [$160 "nM"$],
      [$beta$], [Calcium buffering coefficient], [$0.00023$],
      [$r$], [Radius of compartment], [$0.2 med mu"m"$],
      [$z$], [Valence of calcium], [$2$],
      [$F$], [Faraday's constant], [$9.6485 times 10^4 "C"/"mol"$],
      [$P_"Ca"$], [Maximum rate of calcium removal through pump], [$1923 (mu"m")/"s"$],
      [$c_a$], [#text(red)[Sigmoid midpoint for $g_"GIRK", g_h, g_"AMPA"$]], [1.2],
      [$c_a$], [#text(red)[Sigmoid midpoint for $g_"GABA"$]], [2.4],
      [$c_s$], [#text(red)[Sigmoid slope for ethanol dependent conductances]], [$0.3$],
      [$epsilon$], [#text(red)[numerical cutoff to avoid singularities]], [$1 times 10^(-5)$],
      [$v_"thr"^"DA"$], [#text(red)[DA membrane potential treshold to detect spikes]], [$-40 "mV"$],
      // [$nu$], [Glu input rate used in Figure 6 of @diVolo2019], [$14 "Hz"$],
      // [$N_s$], [Glu input synchronity used in Figure 6 of @diVolo2019], [$14 %$],
    )
  ],
  caption: [
    Model parameters and constants. Parameters that are either not explicitly given or digress from the ones reported in #cite(<diVolo2019>, form: "prose", style: "apa") have a red description.
  ],
) <model-parameters-table>

= Overview of Corrections and Interpretations

#figure(
  text(size: 8pt)[
    #table(
      columns: (1.15fr, 1.25fr, 1.35fr, 1.75fr),
      inset: (x: 5pt, y: 4pt),
      align: (x, y) => { if x == 0 or x == 3 { left + top } else { center + horizon } },
      stroke: (x, y) => { if y == 0 { (bottom: 0.9pt) } else { (bottom: 0.25pt + luma(210)) } },
      fill: (x, y) => { if y == 0 { luma(235) } else if calc.even(y) { luma(248) } },
      table.header[*Item*][*Published Formulation*][*Implementation*][*Rationale*],

      table.cell(colspan: 4, fill: luma(228), inset: (x: 5pt, y: 3pt))[*DA Neurons*],

      [DA calcium gating],
      [$(alpha_c (v)^4) / (alpha_c (v)^4 + beta_c (v)^4)$],
      [$((alpha_c (v)) / (alpha_c (v) + beta_c (v)))^4$],
      [di Volo et al. @diVolo2019 base their model on @Morozova2016, which uses this formulation. Addionally, this formulation is reported in @JoonHa2013.],
      [DA calcium gating $alpha_c (v)$ and $beta_c (v)$],
      [not reported],
      [$alpha_c (v) &= -0.0032 (v + 52) / (exp(-(v + 52) / 3) - 1) \ beta_c (v) &= 0.05 exp(-(v + 57) / 40)$],
      [Taken from @MorozovaMatlab2016, differs only slightly from reported equations in @JoonHa2013.],
      [affinity constant of Hill equation of potassium dependent calcium current for DA neurons],
      [value not reported but misleadingly named $[K^+]$],
      [$K_("Ca") = 160 "nM"$],
      [Taken from @MorozovaMatlab2016, differs only slightly from reported value ($200 "nM"$) in @wilson2000.],

      // [sodium activation and inactivation dynamics for DA neurons], [], [], [see discussion in @sodium-current],
      [sodium activation dynamics for $m$],
      [$(dif m) / (dif t) = alpha_m (v) (1 - m) - beta_m (v) m$],
      [$m = m_infinity (v) = (alpha_m (v)) / (alpha_m (v) + beta_m (v))$],
      [In @JoonHa2013, it is argued that the activation of $m$ can be assumed to be instantaneous, also this matches the implementation in @Morozova2016.],
      [$m$ activation],
      [$alpha_m (v) = (0.1 (v+ 25)) / (exp((v + 25) / 10) - 1)$],
      [$alpha_m (v) = -0.32 (v + 39) / (exp(-(v + 39) / 4)- 1)$],
      // table.cell(rowspan: 4)[#text(red)[add reference]],
      [See @sodium-current.],
      [$m$ deactivation],
      [$beta_m (v) = 4 exp(v / 18)$],
      [$beta_m (v) = 0.28 (v + 4) / (exp((v + 4) / 5) - 1)$],
      [See @sodium-current.],
      [$h$ activation],
      [$alpha_h (v) = 0.07 exp(v / 20)$],
      [$alpha_h (v) = 0.01 exp(-(v + 47) / 18)$],
      [See @sodium-current.],
      [$h$ deactivation],
      [$beta_h (v) = 1 / (exp((v + 30) / 10) + 1)$],
      [$beta_h (v) = 1.25 / (1+ exp(-(v + 24) / 5))$],
      [See @sodium-current.],
      [HCN activation variable],
      [$(dif q)/(dif t) = (q - Q(v)) / tau_q(v)$],
      [$(dif q)/(dif t) = (Q(v) - q) / tau_q(v)$],
      [Taken from @tateno2011, favours a stable equilibrium solution.],
      [voltage dependent time constant for HCN activation variable],
      [$tau_q (v) = 320 + 1850 + exp(-(v + 80) / 18)$],
      [$tau_q (v) = 550 + \ 1860 exp(-((v + 83.6) / 19.4)^2)$],
      [di Volo et al. cite @tateno2011, but value in @tateno2011 differs. Also reported as a comment in @MorozovaMatlab2020.],
      [GIRK current],
      [$I_"GIRK" = g_"GIRK" S_(D 2) (E_"GIRK" - v)$],
      [$I_"GIRK" = g_"GIRK" (E_"GIRK" - v)$],
      [di Volo et al. @diVolo2019 state that $k_(D 2)$ is set to zero in all simulations, which makes $S_(D 2)$ approach $1$ exponentially. See @GIRK-current],

      table.cell(colspan: 4, fill: luma(228), inset: (x: 5pt, y: 3pt))[*GABA Neurons*],
      [electrical coupling between GABA neurons],
      [$I_"el" = g_"el" (v_i - v_j)$ between GABA neurons $i$ and $j$],
      [$I_"el" = g_"el" (V - v_i),$ where $V$ is the average membrane potential over all GABA neurons.],
      [Done this way in @MorozovaMatlab2020. Direct pairwise coupling, i.e. with additional factor of $50$, would lead to nearly perfectly synchronised neurons.],
      [GABA sodium variable $h$],
      [$(dif h)/(dif t) = alpha_h (v) (1 - h) - beta_h (v) h$],
      [$(dif h) / (dif t) = 5 (alpha_h (v) (1 - h) - beta_h (v) h)$],
      [Additional factor of $5$ is found in @MorozovaMatlab2016 and also mentioned in @Wang1996.],
      [$h$ activation],
      [$alpha_h (v) = (0.1 (v + 30))/(1- exp(-(v + 30) / 10))$],
      [$alpha_h (v) = 0.07 exp(-(v + 53) / 20)$],
      [See @GABA-neurons-correction],

      table.cell(colspan: 4, fill: luma(228), inset: (x: 5pt, y: 3pt))[*Ethanol Effects*],
      [sigmoid functions for EtOH dependent parameters],
      [$P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - c_a) / c_s))$],
      [$P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - 3 c_a) / (3 c_s)))$],
      [used EtOH values normalised to 3 $"g/kg"$, see @ethanol-effects],

      table.cell(colspan: 4, fill: luma(228), inset: (x: 5pt, y: 3pt))[*Dopamine Release*],
      [released dopamine concentration per DA neuron spike],
      [$["DA"]_max$ not reported],
      [$["DA"]_max = 0.1 mu"M"$],
      [Taken from @Morozova2016.],
      [DA spike threshold], [not reported], [upward crossing of $-40 "mV"$], [reported in @Morozova2016],
    )
  ],
  caption: [Overview of all discrepancies and changes made to the model of #cite(<diVolo2019>, form: "prose", style: "apa")],
)<table-of-model-changes>

== Dopaminergic Neurons

=== Calcium Current
<calcium-current>
In their supplementary material, #cite(<diVolo2019>, form: "prose", style: "apa") describe gating of the calcium current by the function
$ (alpha_c (v)^4) / (alpha_c (v)^4 + beta_c (v)^4) $
without explicitly giving $alpha_c$ or $beta_c$ and refer to @Kuznetsov2005.
However, #cite(<Kuznetsov2005>, style: "apa", form: "prose") report calcium gating as
$ ((alpha_c (v)) / (alpha_c (v) + beta_c (v)))^4 $
<calcium-gating-correct>
and give
$ alpha_c (v) = -0.0032(v + 50) / (exp(-(v + 50) / 5) - 1) quad beta_c (v) = 0.05 exp(-(v + 55) / 40). $
<alpha_c-and-beta_c-wrong>
Since di Volo et al. base their work on their previous work in @Morozova2016 and its implementation (to be found in @MorozovaMatlab2016), which uses @calcium-gating-correct, we decided for this choice in our implementation too.
It must be noted, that Morozova et al.'s implementation @MorozovaMatlab2016 offsets @alpha_c-and-beta_c-wrong by $2"mV"$ and differs in the denominator used in the exponential term of $alpha_c$.
I.e. it uses
$ alpha_c (v) = -0.0032(v + 52) / (exp(-(v + 52) / 3) - 1) quad beta_c (v) = 0.05 exp(-(v + 57) / 40), $
<alpha_c-and-beta_c-correct>
which we use for our implementation as well.

In short, calcium gating follows @calcium-gating-correct and @alpha_c-and-beta_c-correct.

=== Calcium dependent Potassium Current
Di Volo et al. @diVolo2019 report gating of the calcium dependent potassium current by a Hill equation
$ (["Ca"^(2+)]^4) / (["Ca"^(2+)]^4 + [K^+]^4). $
To our understanding, this formulation is unfortunate,
as $[K^+]$ in this equation does not refer to literal potassium concentration but rather the dissociation constant $K_("Ca")$.

The Hill coefficient of four is reported in @koehler1996.

Di Volo et al. @diVolo2019 do not explicitly state their used dissociation constant.
In @wilson2000, a dissociation constant of $K_("Ca") = 200 "nM"$ is reported,
but in @MorozovaMatlab2016 Morozova et al. use $K_("Ca") = 160 "nM".$
As @diVolo2019 is based on @Morozova2016, we decided to use $K_("Ca") = 160 "nM"$ as well.

=== Sodium Current
<sodium-current>
In the supplementary material of @diVolo2019, di Volo et al., the sodium activation $m$ and sodium inactivation $h$ are reported to obey the following Hodgkin Huxley type equations
$
  (dif m) /(dif t) & = alpha_m (v)(1 - m) - beta_m (v) m \
  (dif h) /(dif t) & = alpha_h (v)(1 - h) - beta_h (v) h,
$
<sodium-activation-and-inactivation-dynamic>
where
$ alpha_m (v) = (0.1 (v + 25)) / (exp((v + 25) / 10) -1), quad beta_m (v) = 4 exp(v / 18) $
and
$ alpha_h (v) = 0.07 exp(v / 20), quad beta_h (v) = 1 / (exp((v + 30) / 10) + 1). $
<alpha-h-and-beta-h-DA-di-volo>
However, to our understanding, these equations do not seem to be consistent with the activation and inactivation dynamics for sodium reported in @Gerstner2014 (e.g. see @Gerstner2014[Figure 2.3]).
For example, @Gerstner2014 states, that the steady state value $h_infinity (v) = (alpha_h (v)) / (alpha_h (v) + beta_h (v))$ for $h$ decreases to zero for increasing voltage.
Contrarily, with the definition of $alpha_h$ and $beta_h$ as in @alpha-h-and-beta-h-DA-di-volo, $h_infinity$ goes to $1$ as $v$ increases.

Therefore, we decided to use the formulation of #cite(<Morozova2016>, form: "prose", style: "apa") for the activation and inactivation dynamics of the sodium channel.
In particular, dynamics of $m$ are assumed to be instantaneous, i.e. $m = m_infinity (v) = (alpha_m (v)) / (alpha_m (v) + beta_m (v))$,
where
$ alpha_m (v) = -0.32 (v + 39) / (exp(-(v + 39) / 4) - 1), quad beta_m (v) = 0.28 (v + 4) / (exp((v + 4) / 5) - 1). $
The activation respectively inactivation rates for $h$ are then given by
$ alpha_h (v) = 0.01 exp(-(v + 47) / 18), quad beta_h (v) = 1.25 /(1 + exp(-(v + 24) / 5)). $

In @da-sodium-activation-comparison-figure, an overview of different formulations for sodium activation is given.
In the fourth column, $tau_h = 1 / (alpha_h + beta_h)$ is plotted.
Notably, the time scale for di Volo et al.'s reported formulation is approximately one magnitude lower than Morozova et al.'s.

Furthermore, also note that $tau_h$ as reported in @JoonHa2013 reaches values greater than $10^5 "ms"$.
Since the formulations of @JoonHa2013 and @kuznetsov2006 only differ in the definition of $beta_h$, we presume that this is likely a transcription error.

#figure(
  image("../scripts/misc/da_sodium_activation_comparison.png"),
  caption: [Comparison of different activations/inactivations and time constants for sodium activation of DA neurons.],
) <da-sodium-activation-comparison-figure>

=== Cyclic Nucleotide-Gated (HCN) Current
<HCN-current>
The HCN current $I_h = g_h q (E_h - v)$ is reported to depend on the activation variable $q$,
which in turn obeys the differential equation
$ (dif q) / (dif t) = (q - Q(v)) / (tau_q (v)), $
<HCN-activation-differential-equation-wrong>
where
$ Q(v) = 1 / (1 + exp((v + 70) / 10)) quad "and" quad tau_q (v) = 320 + 1850 + exp(-(v + 80) / 18). $
This activation is reported to follow @tateno2011.

However, to our understanding, there are at least two issues with this formulation.
First, the equilibrium solution $q = Q(v)$ is unstable, as for fixed $v$ the derivative of the right hand side of @HCN-activation-differential-equation-wrong with respect to $q$ is positive (it is $1/(tau_q (v))$ to be precise).
Most likely, this is just a sign error and the authors intended to use the equation
$ (dif q) / (dif t) = (Q(v) - q) / (tau_q (v)) $
<HCN-activation-differential-equation-correct>
instead, which is on par with the usual formulation of gating variables in Hodgkin-Huxley models @Gerstner2014.

Nonetheless, even this definition is not quite what is reported in the reference @tateno2011.
In Tateno et al. @tateno2011, the activation variable $q$ is defined to obey the differential equation in @HCN-activation-differential-equation-correct,
but they state
$ tau_q (v) = 550 + 1860 exp(-((v + 83.6) / 19.4)^2). $
Since this very activation function is stated as a comment in @MorozovaMatlab2020, we decided to use this definition as well.


=== GIRK Current
<GIRK-current>
According to @diVolo2019, activation of the GIRK Current, $S_"D2"$, obeys the differential equation
$ (dif S_(D 2)) / (dif t) = (1 - k_(D 2) "DA" - S_(D 2)) / tau , $
<SD2_differential_equation_full>
where $tau$ is set to $500 "ms"$.
In the last sentence of the corresponding paragraph,
it is said that in all simulations reported $k_(D 2)$ is set to zero without affecting the results qualitatively.
In that case @SD2_differential_equation_full reduces to
$ (dif S_(D 2)) / (dif t) = (1 - S_(D 2)) / tau, $
which is solved by
$S_(D 2) = 1 - (1 - S_(D 2)(0))exp(-1/500 t)$.

As this solution approaches $1$ exponentially,
we decided to not use the activation variable $S_(D 2)$ and instead use $I_"GIRK" = g_"GIRK" (E_"GIRK" - v)$ directly.


== GABA Neurons
<GABA-neurons-correction>
// $
//   c_m frac(dif v, dif t) &= underbrace(I_"leak" + I_"K" + I_"Na", "intrinsic currents") + underbrace(I_"el", "electrical coupling") + underbrace(I_"AMPA" + I_"NMDA", "synaptic currents")
// $

With the formulation presented in the appendix of @diVolo2019, a GABA neruons does not show intrinsic osciallations.
Comparing to the implementation of @Morozova2016, i.e @MorozovaMatlab2016, there is an additional factor of five in the derivative of $h$ and also its activation rate $alpha_h$ differs.
I.e. in @diVolo2019
$
  (dif h) / (dif t) = alpha_h (1 - h) - beta_h h, quad alpha_h (v) = 0.01 exp(-(v + 47) / 18)
$
is stated, whereas the implementation @MorozovaMatlab2016 of @Morozova2016 uses
$
  
  (dif h) / (dif t) = 5 (alpha_h (1 - h) - beta_h h) quad "and" quad alpha_h (v) = 0.07 exp(-(v + 53) / 20).
$
<correced-GABA-sodium>
In @GABA-sodium-comparison, the different formualations are visualised.
In particular notice the differences between $tau_h$ in both formualations.

Furthermore, the additional factor of five is mentioned in @Wang1996.
Since @Wang1996 is the original reference and the dynamics in @correced-GABA-sodium show intrinsic osciallations,
we decided to use @correced-GABA-sodium too we decided to use @correced-GABA-sodium in the implementation as well.
#figure(
  image("../scripts/misc/gaba_sodium_activation_comparison.png"),
  caption: [Comparison of different formulations for sodium activation for GABA neurons.],
)
<GABA-sodium-comparison>

== Ethanol Effects
<ethanol-effects>
#cite(<diVolo2019>, style: "apa", form: "prose") take EtOH affects into account by changing certain conductances.
This is done in a sigmoidal fashion and they report
$ P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - c_a) / c_s)), $
where $P_0$ denotes conductance in the absence of EtOH,
$P_max$ the maximal conductance for high EtOH concentrations and $x$ EtOH concentration in $"g"/"kg"$.
For the conductances $g_"GIRK"$, $g_h$ and $g_"AMPA"$,
the parameter $c_a = 0.4$ is stated and $c_a = 0.8$ for GABA conductance $g_"GABA"$.
The slope of the sigmoid function is set to $c_s = 0.1$ for all four of these conductances.
Graphically, this is shown in @etoh-sigmoid-di-volo.
#figure(
  image("../scripts/misc/etoh_sigmoid_di_Volo.svg", width: 200pt),
  caption: [Reported sigmoid functions for EtOH dependent parameters.],
)<etoh-sigmoid-di-volo>

However, later in the article, #cite(<diVolo2019>, form: "prose", style: "apa") state:
#quote(attribution: [#cite(<diVolo2019>, style: "apa")], block: true)[
  at sufficiently low EtOH concentrations (0–2 g/kg), the increase in the AMPA and
  HCN channel conductances by EtOH produces an increase in DA
  neuron average firing rate. At these concentrations, the GABA
  receptor conductance is not strongly affected by EtOH. On the contrary, at high EtOH concentrations (2–3 g/kg), the GABAR conduc-
  tance on the DA neuron becomes sufficiently high to decrease the
  DA neuron firing rate and eventually (e.g. 3 g/kg) drives it below
  the values observed at baseline (no EtOH).
]
Nonetheless, this contradicts their stated sigmoid parametrization.
I.e. in their reported sigmoid function, the GABA conductance $g_"GABA"$ is already close to its maximum for an EtOH concentration of $1 "g/kg"$, whereas they quote that $g_"GABA"$ should not be strongly affected at such an EtOH concentration.

To better match the reported behavior of ethanol affected conductances and also make use of the full range of ethanol concentrations between $0 "g/kg"$ and $3 "g/kg"$, we interpreted $x$ in @etoh-sigmoid-di-volo as EtOH concentration normalized to $3 "g/kg"$, i.e. $x = ["EtOH"] / 3$.
The corresponding reparametrized sigmoid functions are displayed in @etoh-sigmoid-denormalized.
#figure(
  image("../scripts/misc/etoh_sigmoid_changed_sigmoid.svg", width: 200pt),
  caption: [Sigmoid functions for EtOH dependent parameters, denormalized to $3 "g/kg"$.],
)<etoh-sigmoid-denormalized>

= Numerical Implementation
The simulation time is in $"ms"$.
To integrate the system, Euler integration with fixed step-size $Delta t = 0.02 "ms"$ is used.
This reflects the available implementation of @MorozovaMatlab2016.
Initial conditions are either the steady state values, zero or taken from @MorozovaMatlab2016.
Precisely, the inital conditions for the states of the variables of the neurons are presented in the following table:

#figure(
  text(size: 8pt)[
    #table(
      columns: 2,
      align: (x, y) => { if x == 0 or x == 3 { left + top } else { center + horizon } },
      stroke: (x, y) => { if y == 0 { (bottom: 0.9pt) } else { (bottom: 0.25pt + luma(210)) } },
      fill: (x, y) => { if y == 0 { luma(235) } else if calc.even(y) { luma(248) } },
      table.header[*Variable*][*Initial Condition*],

      [$v_0$],[$-60 "mV"$],
      [$["Ca"^(2+)]$],[$40 "nM"$],
      [$h$],[$h_infinity (v_0) = (alpha_h (v_0)) / (alpha_h (v_0) + beta_h (v_0))$],
      [$q$],[$q_infinity (v_0)$],
      [$["DA"]$],[$0 med mu"M"$],


      [$v_0^"G"$],[$-40 "mV"$],
      [$n$],[$n_infinity (v_0^"G") = (alpha_n (v_0^"G")) / (alpha_n (v_0^"G") + beta_n (v_0^"G"))$],
      [$h^"G"$],[$h_infinity^"G" (v_0^"G") = (alpha_h (v_0^"G")) / (alpha_h (v_0^"G") + beta_h (v_0^"G")) $],
      [$"GABA"$],[$"GABA"_infinity (v_0^"G") = frac(g_"spike" (v_0^"G"), tau_"gact") / (frac(g_"spike" (v_0^"G"), tau_"gact") + frac(1 - g_"spike" (v_0^"G"), tau_"gdeact"))$]

    )
  ],
  caption: [Initial conditions for states of DA and GABA neurons.]
)

The synaptic activation and desensitization variables are likewise initialised to their steady state values in the absence of glutamatergic input, i.e.
$
  s^"act, AMPA"_infinity = frac(frac(j(0), tau_"act"), frac(j(0), tau_"act") + frac(1 - j(0), tau_"deact")), quad
  s^"des, AMPA"_infinity = frac(frac(1 - j(0), tau_"desrel"), frac(1 - j(0), tau_"desrel") + frac(j(0), tau_"des")) quad "and" quad
  s^"act,NMDA"_infinity = frac(frac(j(0), tau_"nact"), frac(j(0), tau_"nact") + frac(1 - j(0), tau_"ndeact")).
$

Some of the activation and inactivation rates, for example presentend in @DA-rates, are not defined everywhere. 
In theory, in all these cases the singularities are removable and l'Hôptial's rule could be aplied to evaluate the limits.
However, we instead approximate such limits by using numerical cutoffs.  
For example, if a function $f$ is defined everywhere but at $x_0$, we performed calculations with $f(x_0 + epsilon)$ for $epsilon = 10^(-5)$ whenever $abs(x - x_0) < epsilon$ instead of $f(x)$.
This implementation choice follows the implementation of @Morozova2016 in @MorozovaMatlab2016. 

To implement dopamine release, DA spikes are detected whenever DA membrane potential crosses $-40 "mV"$ upwards.
The this value of the threshold is stated in @Morozova2020.
This meachnism is implemented using callback functions. 

#heading(outlined: false, numbering: none)[Abbreviations]
/ VTA: ventral tegmental area
/ DA: dopamine
/ EtOH: ethanol
/ GIRK: G-protein-coupled inwardly-rectifying potassium
/ Glu: glutamatergic
/ HCN: hyperpolarization-activated cyclic nucleotide-gated
/ NMDA: N-methyl-D-aspartate
/ AMPA: $alpha$-amino-3-hydroxy-5-methyl-4-isoxazolepropionic acid
/ GABA: $gamma$-aminobutyric acid


#bibliography("bibliography.bib", full: true, style: "ieee")
