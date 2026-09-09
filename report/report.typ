#set document(title: "Implementation of VTA Dopamine Model",
  author: "Daniel Schlaugies")


#set page(numbering: "1")
#set par(justify: true)
#set heading(numbering: "1.")
#set math.equation(numbering: "(1)")

#show figure.where(kind: table): set block(breakable: true)

#outline()

= Model

All occurring currents, except from electric coupling between GABA neurons, are of the form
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

== DA Neurons

Time evolution of the membrane potential of a single DA neuron is given by the differential equation
$
  c_m frac(dif v, dif t) &= #context {
    let lower = $underbrace(
      I_"Ca"
      + I_K
      + I_(K, "Ca")
      + I_"sNa"
      + I_"Na"
      + I_"leak"
      + I_h
      + I_"GIRK",
      "intrinsic currents",
    )
    + I_"AMPA"
    + I_"GABA"$

    let upper = $#hide[$I_"Ca"$]
      + #hide[$I_K$]
      + #hide[$I_(K, "Ca")$]
      + #hide[$I_"sNa"$]
      + #hide[$I_"Na"$]
      + #hide[$I_"leak"$]
      + overbrace(
        #hide[$I_h + I_"GIRK" + I_"AMPA" + I_"GABA"$],
        "EtOH dependent",
      )$

    let lower-width = measure(lower).width
    let upper-width = measure(upper).width
    let total-width = calc.max(lower-width, upper-width)

    lower
    h(-lower-width)
    upper
    h(total-width - upper-width)
  }
  + I_"NMDA".
$

=== Calcium Current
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
$ (dif m) /(dif t) &= alpha_m (v)(1 - m) - beta_m (v) m \
(dif h) /(dif t) &= alpha_h (v)(1 - h) - beta_h (v) h, $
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
The activation, respectively inactivation, rates for $h$ are then given by
$ alpha_h (v) = 0.01 exp(-(v + 47) / 18), quad beta_h (v) = 1.25 /(1 +  exp(-(v + 24) / 5)). $
#text(red)[TODO: mention choice for activation used instead and compare to other choices]

In @da-sodium-activation-comparison-figure, an overview of different formulations for sodium activation is given.
In the fourth column, $tau_h = 1 / (alpha_h + beta_h)$ is plotted.
Notably, the time scale for di Volo et al.'s reported formulation is approximately one magnitude lower than Morozova et al.'s.

Furthermore, also note that $tau_h$ as reported in @JoonHa2013 reaches values greater than $10^5 "ms"$.
Since the formulations of @JoonHa2013 and @kuznetsov2006 only differ in the definition of $beta_h$, we presume that this is likely a transcription error. 

#figure(
  image("../scripts/misc/da_sodium_activation_comparison.png"),
  caption: [Comparison of different formulations for sodium activation of DA neurons.]
) <da-sodium-activation-comparison-figure>

=== Cyclic Nucleotide-Gated (HCN) Current
The HCN current $I_h = g_h q (E_h - v)$ is reported to depend on the activation variable $q$,
which in turn obeys the differential equation
$ (dif q) / (dif t) = (q - Q(v)) / (tau_q (v)), $
<HCN-activation-differential-equation-wrong>
where
$ Q(v) = 1 / (1 + exp((v + 70) / 10)) quad "and" quad tau_q (v) = 320 + 1850 + exp(-(v + 80) / 18). $
This activation is reported to follow @tateno2011.

However, to our understanding, there are at least two issues with this formulation.
First, the equilibrium solution $q = Q(v)$ is unstable, as for fixed $v$ the derivative of the right hand side of @HCN-activation-differential-equation-wrong with respect to $q$ is positive (it is $1$ to be precise).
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
$ S_(D 2) = 1 - (1 - S_(D 2)(0))exp(-1/500 t)$.

As this solution approaches $1$ exponentially,
we decided to not use the activation variable $S_(D 2)$ and instead use $I_"GIRK" = g_"GIRK" (E_"GIRK" - v)$ directly.


== GABA Neurons
  
$
  c_m frac(dif v, dif t) &= underbrace(I_"leak" + I_"K" + I_"Na", "intrinsic currents") + underbrace(I_"el", "electrical coupling") + underbrace(I_"AMPA" + I_"NMDA", "synaptic currents")
$

#figure(
  image("../scripts/misc/gaba_sodium_activation_comparison.png"),
  caption: [Comparison of different formulations for sodium activation for GABA neurons.]
)

== Ethanol Effects
<ethanol-effects>
#cite(<diVolo2019>, style: "apa", form: "prose") take EtOH affects into account by changing certain conductances.
This is done in a sigmoidal fashion and they report
$ P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - c_a) / c_s)), $
where $P_0$ denotes conductance in the absence of EtOH,
$P_max$ the maximal conductance for high EtOH concentrations and $x$ EtOH concentration in $"g"/"kg"$.
For the conductances $g_"GIRK"$, $g_h$ and $g_"AMPA"$,
the parameter $c_a = 0.4$ are stated and $c_a = 0.8$ for GABA conductance $g_"GABA"$.
The slope of the sigmoid function is set to $c_s = 0.1$ for all conductances.
Graphically, this is shown in @etoh-sigmoid-di-volo.
#figure(
  image("../scripts/misc/etoh_sigmoid_di_Volo.svg", width: 200pt),
  caption: [Reported sigmoid functions for EtOH dependent parameters.]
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

To better match the reported behavior of ethanol affected conductances and also make use of the full range of ethanol concentrations between $0 "g/kg"$ and $3 "g/kg"$, we interpreted $x$ in @etoh-sigmoid-di-volo as EtOH concentration normalized to $3 "g/kg"$, i.e. $tilde(x) = x / 3$.
The corresponding reparametrized sigmoid functions are displayed in @etoh-sigmoid-denormalized.
#figure(
  image("../scripts/misc/etoh_sigmoid_changed_sigmoid.svg", width: 200pt),
  caption: [Sigmoid functions for EtOH dependent parameters, denormalized to $3 "g/kg"$.]
)<etoh-sigmoid-denormalized>

== Complete Specification of the Dynamical System
With all the implemented corrections and made choices, the complete dynamical system is described by the following set of (differential) equations:
$
  c_m frac(dif v, dif t) &= g_l (E_l - v) + overline(g)_"K" 1 / (1 + exp(-(v + 10) / 7)) (E_"K" - v) + overline(g)_"KCa" ["Ca"]^4 / (["Ca"]^4 + 160^4) (E_"KCa" - v) \
  &+ med overline(g)_"Ca" ((alpha_c (v)) / (alpha_c (v) + beta_c (v)))^4 (E_"Ca" - v) + overline(g)_"sNa" 1 / (1 + exp(-(v + 50) / 5)) (E_"Na" - v) \
  &+ med overline(g)_"Na" m^3 h (E_"Na" - v) + P_"GIRK" (["EtOH"]) (E_"K" - v)
$


== Overview of Corrections and Interpretations

#figure(
  text(size: 8.5pt)[
  #table(
    columns: (1.15fr, 1.25fr, 1.35fr, 1.75fr),
    inset: (x: 5pt, y: 4pt),
    align: (x, y) => {
      if x == 0 or x == 3 {
        left + top
      } 
      else {
        center + horizon
      }
    },
    stroke: (x, y) => {
      if y == 0 {
        (bottom: 0.9pt)
      }
      else {
        (bottom: 0.25pt + luma(210))
      }
    },
    fill: (x, y) => {
      if y == 0 {
        luma(235)
      }
      else if calc.even(y) {
        luma(248)
      }
    },
    table.header[*Item*][*Published Formulation*][*Implementation*][*Rationale*],

    table.cell(
      colspan: 4,
      fill: luma(228),
      inset: (x: 5pt, y: 3pt)
    )[*DA Neurons*],

    [DA calcium gating],[$(alpha_c (v)^4) / (alpha_c (v)^4 + beta_c (v)^4)$],[$((alpha_c (v)) / (alpha_c (v) + beta_c (v)))^4$],[di Volo et al. @diVolo2019 base their model on @Morozova2016, which uses this formulation. Addionally, this formulation is reported in @JoonHa2013.],
    [DA calcium gating $alpha_c (v)$ and $beta_c (v)$],[not reported],[#text(size: 8pt)[$alpha_c (v) &= -0.0032 (v + 52) / (exp(-(v + 52) / 3) - 1) \ beta_c (v) &= 0.05 exp(-(v + 57) / 40)$]],[Taken from @MorozovaMatlab2016, differs only slightly from reported equations in @JoonHa2013.],
    [affinity constant of Hill equation of potassium dependent calcium current for DA neurons],[value not reported but misleadingly named $[K^+]$],[$K_("Ca") = 160 "nM"$],[Taken from @MorozovaMatlab2016, differs only slightly from reported value ($200 "nM"$) in @wilson2000.],



    [sodium activation and inactivation dynamics for DA neurons],[],[],[see discussion in @sodium-current],
    [sodium activation dynamics for $m$],[$(dif m) / (dif t) = alpha_m (v) (1 - m) - beta_m (v) m$],[$m = m_infinity (v) = (alpha_m (v)) / (alpha_m (v) + beta_m (v))$],[In @JoonHa2013, it is argued that the activation of $m$ can be assumed to be instantaneous, also this matches the implementation in @Morozova2016.],
    [$m$ activation],[$alpha_m (v) = (0.1 (v+ 25)) / (exp((v + 25) / 10) - 1)$],[$alpha_m (v) = -0.32 (v + 39) / (exp(-(v + 39) / 4)- 1)$],[#text(red)[TODO: explain]],
    [$m$ deactivation],[$beta_m (v) = 4 exp(v / 18)$],[$beta_m (v) = 0.28 (v + 4) / (exp((v + 4) / 5) - 1)$],[#text(red)[TODO]],
    [$h$ activation],[$alpha_h (v) = 0.07 exp(v / 20)$], [$alpha_h (v) = 0.01 exp(-(v + 47) / 18)$], [#text(red)[TODO]],
    [$h$ deactivation], [$beta_h (v) = 1 / (exp((v + 30) / 10) + 1)$],[$beta_h (v) = 1.25 / (1+ exp(-(v + 24) / 5))$],[#text(red)[TODO]],
    [HCN activation variable],[$(dif q)/(dif t) = (q - Q(v)) / tau_q(v)$],[$(dif q)/(dif t) = (Q(v) - q) / tau_q(v)$],[Taken from @tateno2011, favours a stable equilibrium solution.],
    [GIRK current], [$I_"GIRK" = g_"GIRK" S_(D 2) (E_"GIRK" - v)$], [$I_"GIRK" = g_"GIRK" (E_"GIRK" - v)$], [di Volo et al. @diVolo2019 state that $k_(D 2)$ is set to zero in all simulations, which makes $S_(D 2)$ approach $1$ exponentially. See @GIRK-current],
    [voltage dependent time constant for HCN activation variable],[$tau_q (v) = 320 + 1850 + exp(-(v + 80) / 18)$],[$tau_q (v) = 550 + \ 1860 exp(-((v - 83.6) / 19.4)^2)$],[di Volo et al. cite @tateno2011, but value in @tateno2011 differs. Also reported as a comment in @MorozovaMatlab2020.],
  
    table.cell(
      colspan: 4,
      fill: luma(228),
      inset: (x: 5pt, y: 3pt)
    )[*GABA Neurons*],
    [electrical coupling between GABA neurons],[$I_"el" = g_"el" (v_i - v_j)$ between GABA neurons $i$ and $j$],[$I_"el" = g_"el" (V - v_i),$ where $V$ is the average membrane potential over all GABA neurons.],[Done this way in @MorozovaMatlab2020. #text(red)[TODO: add detailed analysis (e.g. section) why to take average instead fo sum]],
    [GABA sodium variable $h$],[$(dif h)/(dif t) = alpha_h (v) (1 - h) - beta_h (v) h$],[$(dif h) / (dif t) = 5 (alpha_h (v) (1 - h) - beta_h (v) h)$],[Additional factor of $5$ is found in @MorozovaMatlab2016 and also mentioned in @Wang1996.],
    [$h$ activation],[$alpha_h (v) = (0.1 (v + 30))/(1- exp(-(v + 30) / 10))$],[$alpha_h (v) = 0.07 exp(-(v + 53) / 20)$],[#text(red)[TODO: write section about this and give comparison]],

    table.cell(
      colspan: 4,
      fill: luma(228),
      inset: (x: 5pt, y: 3pt)
    )[*Other*],
    [sigmoid functions for EtOH dependent parameters],[$P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - c_a) / c_s))$],[$P(x) = P_0 + (P_max - P_0) / (1 + exp(-(x - 3 c_a) / (3 c_s)))$],[used EtOH values normalised to 3 $"g/kg"$, see @ethanol-effects],

    table.cell(
      colspan: 4,
      fill: luma(228),
      inset: (x: 5pt, y: 3pt)
    )[*Dopamine Release*],
    [released dopamine concentration per DA neuron spike],[$["DA"]_max$ not reported],[$["DA"]_max = 0.1 "uM"$],[Taken from @Morozova2016.],
    [DA spike threshold],[not reported],[upward crossing of $-40 "mV"$],[reported in @Morozova2016]
    ),
  ],
  caption: [Overview of all discrepancies and changes made to the model of #cite(<diVolo2019>, form: "prose", style: "apa")],
)<table-of-model-changes>

= Numerical Implementation
Simulation time is in $"ms"$.
Euler integration with step-size $Delta t = 0.02 "ms"$, as in @MorozovaMatlab2016.
Initial conditions steady state or as in @MorozovaMatlab2016.

== Initial Conditions and Thresholds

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