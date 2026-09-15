# vta-dopamine
Julia implementation of the ventral tegmental area (VTA) circuit model from:

> di Volo, M., Morozova, E.O., Lapish, C.C., Kuznetsov, A. and Gutkin, B. (2019), Dynamical ventral tegmental area circuit mechanisms of alcohol-dependent dopamine release. Eur J Neurosci, 50: 2282-2296. https://doi.org/10.1111/ejn.14147

The model combines dopamine (DA) neurons, a GABA population, glutamatergic  inputs, dopamine release/uptake and ethanol-dependent conductance modulation.

## Requirements

- Julia >= 1.12.6
- GNU Make
- Typst (only required to build the report PDF)
- A graphical or headless-capable Julia plotting setup; the plotting scripts use `Plots.jl`

## Setup

Clone the repository and enter it:

```bash
git clone git@github.com/danielschlaugies/vta-dopamine 
cd vta-dopamine
```

Instantiate the exact Julia environment recorded in `Project.toml` and `Manifest.toml`:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Optionally precompile dependencies to reduce the first plotting run's startup time:

```bash
julia --project=. -e 'using Pkg; Pkg.precompile()'
```

<!-- Run the test suite:

```bash
make test
```

Equivalent direct Julia command:

```bash
julia --project=. test/runtests.jl
``` -->

## Generate figures and report

The Makefile is the primary entry point to generate plots.

```bash
make all
```

This generates the Makefile-managed figures and compiles `report/report.pdf`.
However, note that this runs computationally demanding simulations.
These might, depending on the used hardware, take several minutes to complete.

To build selected groups:
```bash
make da_figures
make gaba_figures
make figure_1_B
make figure_3_B
make etoh_figures
make morozova_like_figures
make figure_6
make sodium_activation_figures
make report
```

`figure_6` uses Julia threads automatically. To choose a specific thread count, invoke Julia targets manually or set the available Julia threading configuration as appropriate for your environment.

To remove Makefile-generated figure and report artifacts:

```bash
make clean
```

## Example
The following code snippet illustrates how the circuit model is set up and integrated.
It simulates 10 seconds with fixed 0.02ms step-size and prints the spike count and firing rate of the first DA neuron.
```julia
using Random
using Distributions

import OrdinaryDiffEq as DE
import OrdinaryDiffEqLowOrderRK

using VTADopamine

const SEED = 1234
const N_DA::Int64 = 100
const N_GABA::Int64 = 50
const N_GLU::Int64 = 50
const DURATION_MS = 10_000.0
const DT_MS = 0.02

rng = Xoshiro(SEED)

# set up leak conductances and connections between GABA and DA neurons
g_l = rand(rng, Distributions.Uniform(0.13, 0.23), N_DA)
g_gl = rand(rng, Distributions.Uniform(0.025, 0.075), N_GABA)
gaba_da_connections = Matrix{Int64}(undef, 10, N_DA)
for da_index in 1:N_DA
    gaba_da_connections[:, da_index] .= randperm(rng, N_GABA)[1:10]
end

# Generate 50 14Hz Glu afferents and enforced synchrony between 7 of the 50 units and turn their 1-ms spike-count signal into
# the continuous coincidence gate used by the synaptic equations.
spike_times_s, _ = Glu.glu_spikes(
    N_GLU, DURATION_MS / 1000.0, 14.0, 0.14, 4.0, 5.0; rng,
)
# `bin_spike_counts` needs time in milliseconds
spike_counts = Glu.bin_spike_counts(spike_times_s .* 1000.0, DURATION_MS)
glu_input = Parameters.j_sigmoid.(spike_counts)

# set EtOH concentration
etoh_concentration = 0.0
# set up model parameters
p = Parameters.ModelParameters(
    N_DA,
    N_GABA,
    g_l,
    g_gl,
    gaba_da_connections,
    glu_input,
    etoh_concentration,
    Parameters.denormalized_g_h(etoh_concentration),
    Parameters.denormalized_g_GIRK(etoh_concentration),
    Parameters.denormalized_g_AMPA_DA(etoh_concentration),
    Parameters.denormalized_g_GABA(etoh_concentration),
)
# set initial conditions
u0 = SmallNetwork.get_initial_conditions(p)
# define the problem
problem = DE.ODEProblem(SmallNetwork.small_network!, u0, (0.0, DURATION_MS), p)
# integrate it
solution = DE.solve(
    problem,
    OrdinaryDiffEqLowOrderRK.Euler();
    dt = DT_MS,
    saveat = 0.1, # only save every fifth step
)

# The first DA voltage is state 4: the first three states are Glu synapse gates.
first_da_voltage_mv = solution[4, :]
spikes = Utils.spike_times(solution.t, first_da_voltage_mv, -40.0)
rate_hz = length(spikes) / (DURATION_MS / 1000.0)
println("DA neuron 1: $(length(spikes)) spikes, $(round(rate_hz; digits=2)) Hz")
```

## Repository layout

| Path | Contents |
| --- | --- |
| [`Makefile`](Makefile) | Reproducible build targets for figures, tests and Typst report. |
| [`Project.toml`](Project.toml) | Julia project dependencies and compatibility constraints. |
| [`Manifest.toml`](Manifest.toml) | Absolute record of the state of the packages in the environment. |
| [`src/`](src/) | Julia package source code for the VTA model. |
| [`src/VTADopamine.jl`](src/VTADopamine.jl) | Package module definition; includes and exports the model submodules. |
| [`src/parameters.jl`](src/parameters.jl) | Model constants, ethanol response maps, and typed parameter structures. |
| [`src/equations.jl`](src/equations.jl) | Membrane-current, gating, synapse, and related model equations. |
| [`src/da_intrinsic.jl`](src/da_intrinsic.jl) | Isolated DA-neuron dynamics and intrinsic-current model. |
| [`src/gaba_intrinsic.jl`](src/gaba_intrinsic.jl) | Isolated GABA-neuron dynamics based on Wang–Buzsáki-style equations. |
| [`src/glu_spikes.jl`](src/glu_spikes.jl) | Poisson like glutamatergic input, constrained synchrony, and binned coincidence signals. |
| [`src/small_network.jl`](src/small_network.jl) | Coupled DA/GABA network, connectivity, synapses, dopamine release, and complete network ODE. |
| [`src/utils.jl`](src/utils.jl) | Analysis helpers, including spike detection, firing frequency, ISI CV, and burst metrics. |
| [`scripts/`](scripts/) | Executable workflows: simulations, parameter sweeps, plotting, diagnostics, and figure reproduction. |
| [`scripts/DA/`](scripts/DA/) | DA intrinsic and tonic NMDA/GABA conductance figures. |
| [`scripts/GABA/`](scripts/GABA/) | GABA intrinsic, coupling, and network analyses. |
| [`scripts/figure_1/`](scripts/figure_1/), [`scripts/figure_3/`](scripts/figure_3/), [`scripts/figure_6/`](scripts/figure_6/) | Scripts used for the corresponding figures in the original paper. |
| [`scripts/figure_2/`](scripts/figure_2/) | Command-line parameter sweeps and heat-map plotting workflows. |
| [`scripts/misc/`](scripts/misc/) | Supporting diagnostics and comparison plots, including ethanol and sodium-activation plots. |
| [`test/runtests.jl`](test/runtests.jl) | Regression and unit tests for utilities, intrinsic firing ranges, current signs, and model behavior. |
| [`report/`](report/) | Typst source, bibliography, and generated PDF report. |
| [`presentation/`](presentation/) | Presentation source, figures, and rendered PDFs. |

## Reproducibility notes

- Run all Julia commands with `--project=.` so that the repository’s pinned environment is used.
- Simulation scripts seed their random-number generators explicitly; retain the command, seed, duration, grid choice, and generated CSV alongside any reported result.
- Time is represented in milliseconds within the model. Convert firing rates between Hz and mHz explicitly at model interfaces.
- Generated figures are written beside their generating scripts unless an output path/prefix is supplied on the command line.


## Compilation of Matlab mex files
A partial implementation of an older paper, namely
> Morozova EO, Myroshnychenko M, Zakharov D, et al. Contribution of synchronized GABAergic neurons to dopaminergic neuron firing and bursting. J Neurophysiol 116: 1900-1923, 2016. https://doi.org/10.1152/jn.00232.2016.

is [available on ModelDB](https://github.com/ModelDBRepository/206380).
To compile the C++ MEX function, GCC 12 is required.
 ```bash
matlab-mex CXX=/usr/bin/g++-12 CC=/usr/bin/gcc-12 <mex-file>.cpp
 ```

## Use of AI and coding agents
This project was developed with assistance from large language models and coding agents.
These tools were used to support tasks such as drafting and revising code and documentation, navigating the literature and codebase,
generating tests and identifying potential implementation issues.

Scientific interpretation, model-design decisions, parameter choices, verification, and responsibility for the correctness and reproducibility of this implementation remain with me.
AI-generated output was not treated as an authoritative scientific source and was checked against the cited literature,
reference implementations and numerical tests where applicable.
