# Discrete vector-potential (A) pipeline — mode-2 band compression

The A12 encoder/reconstructor of the validated mode-2 recipe (A 12-bit +
band-p 8-bit = 24.2x interior at N=50) is the C++ utility **resimPotential**
(`applications/resimPotential`, built by `wmake` with PETSc; man page:
`man/man1/resimPotential.1`). It replaces the retired numpy campaign scripts
(stage2_batch_phigen / stage2_encode / stage2_recon_U_batch /
stage2_pin_export / stage2_combined_batch / measure_zstd_Ap) with one CLI
carrying the same math.

Algorithm (unchanged): build the edge->face->cell incidence of the band
cellZone (chain complex, d2.d1 = 0 exactly — verified at startup); fit
curl A = phi* per frame by least squares (PETSc KSPLSQR, min-norm gauge; the
scripts used scipy LSMR — same normal-equations stopping family); quantize A
block-floating-point (64-value blocks, m-bit mantissas, round-half-even);
reconstruct U = curl A via Green-Gauss and write it back into the store
frames. Divergence of the reconstruction stays at machine zero for ANY bit
depth — this is what makes deep band-velocity quantization stable (direct
rounding of U/phi re-injects the mass source that crashes the run).

## Usage (window case built by `resimInit -ghostCells`)

```sh
resimPotential -case window -roundtrip -mant 12      # production path, in place
resimPotential -case window -encode -mant 12         # A sidecars only (ship A+p)
resimPotential -case window -reconstruct             # decode sidecars -> band U
resimPotential -case window -report -mant 12,6,2     # residual/divergence/size table
```

The A12 + p8 winner: `-roundtrip -mant 12` here, band p 8-bit via the
direct block-float quantizer (resimQuantize; band p needs NO potential — it
carries no divergence constraint). `-writePhi` additionally exports the
divergence-free interface fluxes (the pin artifact of the retired
pin_export/phigen instruments). See the man page for the full option list,
the sidecar format, and the math summary.

## Measured (C++ port acceptance, Alltest-[1/4]-recipe store, 7760-cell band)

- phi* (target fluxes): byte-identical to the numpy reference on all
  compared frames (Newell-fan Sf, einsum-order dots, reproduced bit-for-bit).
- d2.d1 = 0 holds exactly (max |entry| = 0 in double).
- Divergence of the reconstruction, max|d2 phi|/max|phi*|: 6.8e-16 (A f64),
  7.2e-16 (A 12-bit), 5.4e-16 (6-bit), 7.2e-16 (2-bit) — depth-independent
  machine zero — vs 9.5e-8 for float32-rounded fluxes (production band:
  1.9e-15 vs 5.3e-7).
- Reconstruction on identical A agrees with the numpy pipeline to
  2.2e-16 max (one ulp); independently re-fitted A agrees to 3.8e-16 max
  (LSQR-vs-LSMR stopping tails; zero mantissa flips after quantization).
- Deterministic: two runs on identical inputs are byte-identical.

Entropy coding on top of the packed block-float sidecar buys ~2% (per-block
max-abs scaling whitens the blocks) — measured on the production band, not
worth the pipeline.
