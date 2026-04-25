# Phase 2b completion - multi-solve demo on the unit disk

Per plan `docs/superpowers/plans/2026-04-25-disk-phase2b-multisolve-plan.md`.

## Validation summary

- All Phase 2b unit + integration tests pass under `run_all_tests`
  (`131/131 passed, 0 failed`).
- End-to-end smoke (`test_phase2_ma_multisolve_demo`) at small `(N=10, M=3,
  lambda*=0.1)` runs the full stack and writes artifacts with the formal
  anchor gallery.
- The first production run at `(N=20, M=20)` used five anchors and found one
  accepted convex branch. The follow-up production run adds the
  amplitude-preserved `parab_neg_a050` anchor and finds two accepted convex
  branches at `lambda*=1`.

## Production run

- lambda-grid: `[0.1, 0.3, 1, 3, 6, 10, 14, 20]`
- Anchor gallery: 6 anchors (flat / parab_neg / parab_neg_a050 / parab_pos /
  eig1_neg / eig3_neg)
- Selected lambda*: `1` (`lambda_star_source = override`)
- Number of accepted convex branches at lambda*: `2`
- Output directory: `output/disk_phase2b_multisolve/20260425_183800`
- Accepted cluster 2: `parab_neg`, `eig1_neg`; min Hessian eigenvalue
  `0.207614815345479`; L2 norm `3.08125091947229`
- Accepted cluster 3: `parab_neg_a050`; min Hessian eigenvalue
  `0.990969410263513`; L2 norm `0.517634287551595`
- L2 distance between the two accepted representatives:
  `2.566184385139643`

## Phase 2 acceptance gate

The main spec section 7.2 Phase 2 acceptance is ">= 2 distinct convex
solutions separated by L2 distance > 1e-3 at some lambda* in [0.1, 20]".

- If accepted_clusters >= 2: gate passed; proceed to Phase 3.
- If accepted_clusters == 1: rerun the demo with a different lambda* via
  `options.lambda_star_override`; sweep manually if needed.
- If accepted_clusters == 0: investigate Newton / homotopy diagnostics.

The latest production run has `accepted_clusters == 2`, with representative
separation above `1e-3`, so the Phase 2 acceptance gate is met by the formal
reproducible path.

Phase 3 (Lane-Emden baseline comparison) is the next plan.
