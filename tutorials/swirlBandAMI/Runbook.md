# swirlBandAMI — TSG Runbook

TSG (Timisoara Swirl Generator) cylindrical-window extraction and re-simulation
with resimFoam, modes 2 (band) and 3 (face). Validation targets: Bosioc LDV
(W_0/W_1/W_2), Petit, Bergman; plus source-vs-window overlays.

Source case: the OpenFOAM Sig Turbomachinery *Timisoara Swirl Generator*
(<https://openfoamwiki.net/index.php/Sig_Turbomachinery_/_Timisoara_Swirl_Generator>;
Petit et al. 2011, doi:10.5293/IJFMS.2011.4.1.199),
TSRsetup lineage (2.70 M cells, kOmegaSSTSAS, sliding-mesh runner at
920 rpm, dt=4e-4 capped). Window: cone slab z∈[0.075, 0.32] (all validation
stations inside); two resims from ONE store.

## 0. Prerequisites
- resimFoam built; solver links libresimFoam (see resimFoam/README).
- Source run keeps ALL checkpoints in the extraction interval (purgeWrite 0).

## 1. Source run with extraction
Insert `windows/extraction-cylinder.dict` into the source controlDict functions.
One run serves both windows (the upstream disc data is shared; only the two-disc
stress-test uses the downstream disc). Store ≈ 34 GB at every-step post-transient
(t 2.8→7.2). Validation FOs (probes MG0-3/MC1-3, W-section clouds, fieldAverage
from t=2) ride along — the source validates itself against Bosioc/Petit/Bergman.

STATUS NOTE: the current campaign's source run uses the research-tree library
with an equivalent box window — the store format is identical; this campaign
kit consumes it directly.

## 2. Window cases (resimInit)
A. **Salehi window** (headline; cone→outlet, ~690k cells): mesh z 0.075→0.4215.
   resimInit builds the subset from the source case + store; downstream boundary
   = inherited source outlet patch; upstream disc = data patch. IC: subset of a
   source checkpoint at the resim start time.
B. **Two-disc window** (stress-test, ~480k cells): mesh z 0.075→0.32; both discs
   are data patches. Exercises the downstream data boundary where the mode-2 vs
   mode-3 architectural difference lives.

## 3a. Experiment 0 — the k/omega BC-arm question (FIRST resim experiment)
Mode-3 requires gradU and gradp (the 13x sqc lesson). Whether the swirl case
also requires gradk/gradomega is deliberately left to measurement, not theory:
run the full-precision Salehi-window face resim TWICE — (A) k/omega value-arm
only, (B) refGradFieldName gradk/gradomega enabled — and compare rope frequency,
probe spectra and W-profiles vs the source. The store carries both gradients
either way (extraction insurance); whichever variant wins becomes the package
default and the paper reports the comparison.

## 3. Re-simulations
- Mode-3 (face): `resim/mode3-face/boundaryField-snippets.txt`. ≤16 ranks, PCG.
- Mode-2 (band): `resim/mode2-band/fvOptions-snippet.txt`. Scotch, scales.
  FIT spongeThickness to the band depth (read the relax-range log line!).
- Both: single-node, hours-scale; interior writes per analysis tier (statistics
  / U+p dynamics / full 4D — see the cost-of-revisiting table in the docs).

## 4. Validation (each resim + the source)
- `validation/pythonScript/plot_probes.py` — probe pressure histories; FFT →
  rope precession frequency vs experiment.
- `validation/validation/validate.py` + `validation/measurements/LDVdata` —
  W_0/W_1/W_2 mean+RMS velocity profiles vs Bosioc.
- Source-vs-window overlays at matched statistics windows (mind the averaging-
  window convention: source Means start t=2, resim Means start at its t0+margin;
  window-match before comparing, or state the mismatch).

## 5. Quantization campaign (after full-precision validation)
`quantization/PLAN.md` — measure k/ω floors (first ever), retest U/p floors on
swirl physics, static-field tests (means of k/ω in a precessing flow are the
interesting question), compression accounting vs interior and vs source.

## Known constraints (inherited findings)
- 3 fully-constrained band layers (mesh AND data) — the sqc floor.
- Face-mode rank cap ~16; band mode scales to 96.
- Never extrapolate past the extraction window in time.
- BC types of preserved patches must match the source verbatim.
- No extraction of initial fields (fvMeshSubset/AMI hazard) — ICs from
  checkpoints.
