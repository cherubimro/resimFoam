# k/omega quantization plan (first-ever floors for transported turbulence)
Methodology = sqc campaign transplanted: single-field isolation sweeps vs the
full-precision resim baseline; peak validation metrics + rope frequency as the
criteria; one knob per run; skeletons archived before deletion; verify what the
BC READS (fieldTableName lesson).
0. Experiment 0 (BC-arm A/B for k/omega) fixes the mode-3 configuration BEFORE
   any quantization — floors measured on the winning arm.
1. Baselines: full-precision mode-3 and mode-2 resims (Salehi window first).
2. U/p floors: expect sqc-like (U6/p3 face; A-or-U12/p8 band) — confirm on swirl.
3. k sweep: 6/4/3/2 bit block-float; log2-domain quantization as variant B
   (k spans decades). omega sweep: same grid; omega is wall-stiff — expect a
   higher floor; log-domain likely essential.
4. Static tests: static-k, static-omega (means in a PRECESSING flow carry the
   rope's rotating pattern — prediction: static fails harder than sqc's gradp;
   measure anyway, cheap).
5. Composed winner + N-cadence (rope period 63 ms / dt 4e-4 = 157 steps/period;
   sqc-equivalent sparse cadence ≈ every 10th step).
