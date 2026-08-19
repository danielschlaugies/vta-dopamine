# di Volo VTA model — contributor guide

## Scientific source of truth
- Implement the di Volo et al. (2019), DOI 10.1111/ejn.14147, model; treat its Appendix S2/S3 and Table 1 as an intended specification, not infallible executable mathematics.
- Use `literature/Morozova2016.pdf` and the working reference in `206380-master/` to resolve inherited equations and likely appendix transcription/sign/units errors. Preserve di Volo-specific mechanisms and parameters unless evidence supports a correction.
- When sources conflict, prefer the formulation that is dimensionally consistent, biophysically plausible, numerically stable, and reproduces the stated baseline behavior; do not silently choose one source.
- Record every interpretation, correction, and parameter provenance near the code (paper page/equation/table/reference file), including the rationale and a regression test; never tune constants merely to make a plot look right.

## Model fidelity
- Preserve units throughout: mV, ms, µF/cm², mS/cm², µM, and EtOH g/kg. Convert Hz↔ms⁻¹ explicitly at interfaces.
- State the current sign convention once and use it in every ODE. Check reversal-potential behavior and dimensional consistency for each current.
- Use the specified populations: 100 DA cells with `g_l ~ U(0.13,0.23)`, 50 GABA cells with `g_lg = 0.05 + 0.05(U(0,1)-0.5)`, and 10 distinct presynaptic GABA cells per DA cell.
- DA cells are single-compartment HH-style cells (K, Ca, KCa, sNa, GIRK, Ih, leak, Na, AMPA, NMDA, GABA); GABA cells use the Wang–Buzsáki equations. Implement their "pairwise" gap junction as coupling each GABA cell to the GABA population-average membrane potential, not as a sum of pair currents.
- Drive both populations with 50 Poisson Glu afferents; implement synchrony as 5-ms constrained synchronous windows, not an unrelated correlated-Poisson approximation.
- Compute the 1-ms cumulative Glu signal and its continuous sigmoid coincidence gate exactly as stated; AMPA is activation × desensitization, NMDA activation only, with Mg²⁺ voltage block.
- Model DA release as spike-triggered increments plus Michaelis–Menten uptake (`Vmax=0.004 µM/ms`, `Km=0.2 µM`) and sum individual DA concentrations for population output.
- Apply EtOH only through the paper’s HCN, GIRK, DA AMPA, and GABA parameter maps. The paper uses `x = EtOH/(3 g/kg)`, with normalized midpoints 0.4 (HCN/GIRK/AMPA) and 0.8 (GABA) and slope 0.1; because the implementation accepts EtOH in g/kg, use the equivalent midpoints 1.2 and 2.4 g/kg and slope 0.3 g/kg.

## Julia implementation
- Keep equations pure and parameterized; use typed structs, `Float64`, preallocated state/work arrays, and in-place RHS functions. Avoid globals, allocations, and dynamic dispatch in solver loops.
- Treat spike events/discontinuities with callbacks or a fixed-step scheme whose event semantics are tested; never rely on an adaptive solver to infer delta releases or 1-ms pulses.
- Seed all randomness through an explicit `AbstractRNG` and retain seeds/configurations with simulation outputs.
- Separate model equations, input generation, simulation orchestration, analysis, and plotting. Analysis code must not mutate simulated states.

## Verification before claiming reproduction
- Add focused tests for gating limits, rate-function removable singularities, current signs, units, connectivity cardinality, and deterministic seeded inputs.
- Validate isolated DA pacemaking (1–4 Hz) and GABA tonic firing (~20 Hz) before coupled-network experiments.
- Reproduce qualitative targets: input-rate control of mean DA firing, synchrony-driven population bursting/transients, the EtOH inverted-U firing response, and NMDA-block suppression of bursting.
- Compare traces and summary metrics with stated initial conditions, timestep/solver, burn-in, duration, seed ensemble, and uncertainty—not a single hand-picked run.
- Do not change baseline equations/parameters for performance; benchmark optimized code against a clear reference implementation and require numerical agreement within declared tolerances.
