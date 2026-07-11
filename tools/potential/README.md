# Discrete vector-potential (A) pipeline — mode-2 band compression

The A12 encoder/reconstructor used for the validated mode-2 recipe (A 12-bit +
band-p 8-bit = 24.2x at N=50). Algorithm: build the edge->face->cell incidence
(chain complex, d2.d1 = 0), fit curl A = phi* per frame by LSMR (min-norm gauge),
block-float-quantize A, reconstruct U = curl A via Green-Gauss. Divergence of the
reconstruction stays at machine zero for ANY bit depth — this is what makes deep
band-velocity quantization stable (direct rounding of U/phi re-injects the mass
source that crashes the run).

Scripts are campaign instruments: set the mesh/store/frame paths at the top of
each file (no CLI). Order: stage2_batch_phigen.py (target fluxes) ->
stage2_encode.py (LSMR fit + quantize) -> stage2_recon_U_batch.py (write
reconstructed band U back) ; stage2_pin_export.py / stage2_combined_batch.py
drive the composed sweeps; measure_zstd_Ap.py sizes the store. Requires scipy.
