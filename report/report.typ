#set document(title: "Implementation of VTA Dopamine Model",
  author: "Daniel Schlaugies")


#set par(justify: true)
#set heading(numbering: "1.")
#set math.equation(numbering: "(1)")


#outline()

= Model

All occurring currents are of the form
$ I_x = overline(g)_x a_x (E_x - v), $
<general-current>
where the index $x$ refers to the type of current.
In @general-current, $overline(g)_x$ denotes the maximal conductance of the channel and has unit $frac("mS", "cm"^2, style: "horizontal")$.
$a_x$ is a dimensionless #quote(block: false)[gating function] with values between zero and one.
The value $E_x$ is called #quote(block: false)[reversal potential] and is the membrane voltage where the net flow through the channel is zero, respectively the value where direction of ionic current reverses.
Reversal potentials are given in $"mV"$.

For this model, all maximal conductances as well as reversal potentials are assumed to be constant.
In contrast, gating functions can depend on voltage, ionic concentrations and thus transitively also on time.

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
In the supplementary material of @diVolo2019, di Volo et al. describe gating of calcium current by the function
$ (alpha_c (v)^4) / (alpha_c (v)^4 + beta_c (v)^4) $
without explicitly giving $alpha_c$ or $beta_c$ and refer to @Kuznetsov2005.
However, @Kuznetsov2005 report calcium gating as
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

== GABA Neurons

== Overview of Parameters and Activation-Functions

= Numerical Implementation
Euler integration with step-size $Delta t = 0.02$, as in @MorozovaMatlab2016.
Initial conditions steady state or as in @MorozovaMatlab2016.

#bibliography("bibliography.bib", full: true)