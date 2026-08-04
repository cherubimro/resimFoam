---
name: project_tsg_sstsas_next_target_2026-07-05
description: "User signaled potential next spaceTimeWindow target: Timisoara Swirl Generator with omega-SST-SAS — transported k/omega changes the boundary-data requirements vs the sigma (algebraic) campaign"
metadata: 
  node_type: memory
  type: project
  originSessionId: 775c1226-97c9-467a-a7ec-d4fc12eff2cc
---

2026-07-05, user observation closing the sqc-sides campaign: **sigma is algebraic LES** (nu_t diagnosed instantaneously from resolved gradU — why U+p sufficed for the band and U/p/gradU/gradp for faces). **In the Timisoara Swirl Generator they run omega-SST-SAS, where omega (like dynamicKEqn's k_sgs) is a PREDICTOR** — prognostic/transported with history.

**Implications if a TSG windowed re-simulation campaign opens:**
- Mode-2 band must impose k AND omega alongside U/p (~×1.5 band storage; k/omega need own quantization floors — log-scale candidates, positive fields spanning decades, omega wall-stiff).
- Mode-3 faces need k, omega + normal gradients (~×1.5). SAS von-Karman term = resolved-field second derivatives, no extra data.
- nu_t needs no storage in either mode (algebraic from k,omega: nu_t = a1 k / max(a1 omega, S F2)).
- Sigma-campaign conclusions that transfer: methodology (isolation sweeps, floors, static-field tests, event-triggered stability watch); operator-level band advantage likely STRONGER for transported models (band carries turbulence history; face BC hands omega a one-shot value).
- Open questions for TSG: does k tolerate static/coarse? (omega likely not in a precessing-vortex-rope flow); window placement vs rope precession cycle; rotating components/MRF in the window?
- First cheap step: extraction-side audit of the TSG case (fields actually read at boundaries, k/omega dynamic ranges, BC types), before any data generation.

## FINAL WINDOW DESIGN 2026-07-05 (user-refined): ONE extraction, TWO resims
- **Single extraction FO**: box z∈[0.075, 0.32] (both discs; wall clips radially) with fields U p k omega + gradients ≈ 34GB post-transient every-step. NO second FO — the upstream disc data is byte-identical for both windows (user caught the redundancy).
- **Resim A "Salehi window"** (headline, Salehi&Nilsson-precedented cone-alone): mesh z 0.075→outlet(0.4215), ROI ~690k cells; upstream disc = data BC, downstream = INHERITED source outlet patch (far-wake data-boundary problem DELETED by design; only inflow-dominated data surface remains). Consumes the shared upstream data: mode-2 via superset-ghost-store matching (PROVEN by the 2-ghost experiment: unmatched entries → -1, harmless); mode-3 face table = points-mapped or trivial offline split by z-plane (verify mapping once). IC from source checkpoint subsetting.
- **Resim B two-disc window** (architecture stress-test): mesh z 0.075→0.32, ROI ~480k cells, uses both discs' data incl. the downstream data boundary where mode-2-vs-mode-3 physics differs.
- Validation (both): probes MG0-3/MC1-3 + LDV W_0/W_1/W_2 all inside even the smaller window; reproduce probe histories + rope FFT + W-profiles vs Bosioc/Petit/Bergman + source-vs-window overlays.

## RERUN-WITH-EXTRACTION RECIPE (user-approved direction 2026-07-05): mode-2, CYLINDRICAL wall-bounded window
- Window = full cross-section slab of the draft-tube cone between two z-plane cuts (lateral boundary = physical wall = free, like sqc's sides): data surfaces = 2 discs (~12-13k faces at ~1.2-1.5mm cone cells, R≈0.06), 3-layer band ≈ ~40k cells (±50%), per-frame U+p+k+omega = 48 B/cell. Lateral-shell (non-wall-bounded) variant = ~170GB, rejected.
- **FIXED deltaT = 4e-4 PROVEN**: the "adaptive" 7s run actually ran constant dt=4.0e-4 for all 11,165 steps (min=median=p90; capped) through every rope event at maxCo 5. Rerun: deltaT 4e-4, adjustTimeStep no, timeFormat fixed, purgeWrite 3. 7.2s = 18,000 uniform steps ≈ 17.5h @ 96 ranks. Rope ~63ms = 157 steps/period (sqc-equivalent N≈ every 10th step).
- NFS budget: post-transient (t≈2.8→7.2) every-step extraction ≈ 25GB total (fits 32G free); full-run every-step ≈ 40GB (needs ~10G cleanup). TSRsetup mesh = 2,703,588 cells / 8.27M faces.
- ~~Campaign step 1: extraction-side audit~~ **AUDIT COMPLETE 2026-07-05 — all four questions resolved, all cheaper than predicted:**
  1. **ROI selection = box** (extractionRegion.H: boundBox(p1,p2).contains(pt), FO = functionObjects/field/spaceTimeWindowExtract in libspaceTimeWindow, loaded via libs; pimpleFoamExtract is just the solver shell). **Wall-bounded cylindrical slab needs ZERO code**: box z∈[z1,z2] with xy-bounds ⊇ cone radius — the cone wall clips it to the cylinder. (A ~20-line cylinder extractionRegion only if an immersed window is ever wanted.)
  2. **Fields dict-configurable**: dict.readEntry("fields", fieldNames_) → add k, omega. Gradient machinery: scalar path exists (fvc::grad(scalar)→·n, the gradp path ~line 1588); gradk/gradomega = extend the gradient-field knob (config-or-few-lines).
  3. **Scalar spaceTimeWindowAdvective BC EXISTS** (makePatchTypeFieldTypedefs instantiates all types) → mode-3 k/omega face BCs = config-only. Band k/omega = scalarGhostCellConstraint entries (p-proven type). NO new BC code needed anywhere.
  4. **Window design locked by validation geometry**: probes MG0(z=0.121)/MG1(0.172)/MG2(0.222)/MG3(0.271)+MC-ring(0.172); LDV sections W_0 (first pt z=0.0866)/W_1/W_2 (cloud sets in controlDict, Petit-original coords). ⇒ **discs at z1=0.075, z2=0.32** contain ALL validation stations → resim reproduces the full suite (probe histories + rope FFT vs Bosioc/Petit/Bergman; W-section mean+RMS profiles vs LDV; source-vs-window overlays sqc-style). ROI ≈ 480k cells (~17.7% of the 2.7M mesh).
  - Post-move bonus: once subset-mode23-ext's 158G is freed, NFS (~189G free) fits even the full-run every-step dual extraction (~40G) + interior tiers without rolling migration.

## TSG ASSET MAP (verified + backed up 2026-07-05)
USER CONFIRMED 2026-07-05: timisoaraSwirlGeneratorVal IS their kOmegaSSTSAS case that "mostly validates" against Bergman+Petit using Bosioc's old LDV measurements → it is THE source-simulation candidate for a TSG windowed campaign (window in the stator-fixed draft-tube cone → AMI/sliding mesh stays OUTSIDE the window; k+omega join U/p in the stores per above). Saved parallel state t=0.233s resumes for more statistics. Run recipe: 36 ranks multiLevel (3 nodes×12 scotch), hostfile c2/c3/c4, stock pimpleFoam v2512, deltaT 1e-5, rope ~15Hz → ~6.7k steps/period; case must be copied to NFS for multi-node (currently c2-local).
- **THE old validated case (Bergman/Håkan-Nilsson/Petit lineage): c2:/home/bu/timisoaraSwirlGeneratorVal** (4.0G: 0/0.orig, fluentInterface incl. .msh, FULL postProcessing [AMIWeights1/probes1/runnerForces/sampleVelocity], processor dirs = run state, reconstructPar-ready, scaling logs 10-36 cores). ⚠️ c3/c4 copies are EMPTY 4K stubs. Local tar kept at c2:~/timisoaraSwirlGeneratorVal.tar.gz (2.97GB, md5 a5941dbd3d35fabc6ee90437751c7bc8) + **backup on prglinuxlibernew:~** (md5 verified).
- **Overlay validation plots** ("plots done"): workstation /home/bu/oldtsr (PNG+SVG: CoMean/Forces/Head/MaxCo/pressure/probes) → prglinuxlibernew:oldtsr-plots.tar.gz. Related: c1:/home/bu/swirlcompare.tar (same plot family) → prglinuxlibernew.
- **TSGoldModernOF.tar.gz** (old case ported to modern OF, 184M): workstation bigdrive run/ → prglinuxlibernew.
- NEW-mesh era (NOT the validated one): c2:/home/bu/TSRsetup (610M complete skeleton) + TSRrefine (645M) — single-copy on c2, NOT yet backed up off-cluster; workstation bigdrive TSRnewmesh(.tar.gz), oldtsr rig-era logs c1:/home/bu/log.pimpleFoam_TSR{36,48,60,96}*.
- Also workstation bigdrive: timisoaraSwirlGenerator dir (1.2G, 0/0.orig + AMIWeights1/probes1), Fluent injector .cas.h5/.msh.h5.
- **prglinuxlibernew PRE-EXISTING TSG backups (user's own, January)**: TSGhooray.tar.gz (1.6G — COMPLETE Jan workspace: output series tsg_*.vtu + tsg_data_*.csv to ~step 8000, velocity_profiles_*.csv LDV-validation extractions, svn checkout of Petit's timisoaraSwirlGenerator + LDVdata, src/, test logs) + TSGRANSke.tar.gz (3.1G k-epsilon sibling) + TSRFEMmono/FLOWSQC-FEM-TSR/NewTSG-MRF-setup + Swirl_generator_assembly.{scdoc,stp} CAD.
- **The APRIL 7.197s run (kOmegaSSTSAS, 96 ranks, nfs/TSRsetup=new mesh; log.pimpleFoam_TSR96_7s on c1, Apr 22)**: ONLY THE LOG SURVIVES (106MB; segment 2.798→7.197 took ExecutionTime 39028s ≈ 10.8h wall ⇒ ~2.5h/sim-s at 96 ranks; full rerun ≈18h). Fields + raw probe series DELETED everywhere (verified c1-c4/NFS/workstation/prglinux). ⚠️ CORRECTED attributions: swirlcompare.tar plots (t=5.0-6.4s traces) = PETIT'S REFERENCE data, NOT ours; oldtsr overlays = ours-vs-Petit made at t≈3.0 (7 stations MG0-3/MC1-3, all end 3.0s) — no plots exist of the 3.0→7.197 stretch. Rerun idea: combine with spaceTimeWindow extraction for the mode-2 cylindrical-window campaign (source run + data collection in one ~18h pass). Timeline: Apr 15-18 scaling ladder; Apr 20 long run (61MB log) + swirlcompare tar; Apr 22 the 7s continuation. TSRsetup+TSRrefine NOW BACKED UP: prglinuxlibernew:TSRsetup-TSRrefine.tar.gz (474MB, md5 5a7f05f69271ff486f8ef49cb1555a5b, verified) + local tar on c2.
- prglinuxlibernew ls note: FreeBSD ls sorts uppercase before lowercase — always grep the FULL listing, the middle of the alphabet hides in head/tail cuts.

[[project_compression_ideas_backlog_2026-07-02]] [[project_gradU_compression_2026-06-29]]
