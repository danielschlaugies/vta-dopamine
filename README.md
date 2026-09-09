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
- Time is represented in milliseconds within the model. Convert firing rates between Hz and ms⁻¹ explicitly at model interfaces.
- Generated figures are written beside their generating scripts unless an output path/prefix is supplied on the command line.


## Compilation of Matlab mex files
A partial implementation of an older paper, namely
> Morozova EO, Myroshnychenko M, Zakharov D, et al. Contribution of synchronized GABAergic neurons to dopaminergic neuron firing and bursting. J Neurophysiol 116: 1900-1923, 2016. https://doi.org/10.1152/jn.00232.2016.

is [available on ModelDB](https://github.com/ModelDBRepository/206380).
To compile the C++ MEX function, GCC 12 is required.
 ```bash
matlab-mex CXX=/usr/bin/g++-12 CC=/usr/bin/gcc-12 <mex-file>.cpp
 ```
