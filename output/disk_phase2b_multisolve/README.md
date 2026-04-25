# Phase 2b completion - multi-solve demo on the unit disk

Per plan `docs/superpowers/plans/2026-04-25-disk-phase2b-multisolve-plan.md`.

## Validation summary

- All Phase 2b unit + integration tests pass under `run_all_tests`
  (`130/130 passed, 0 failed`).
- End-to-end smoke (`test_phase2_ma_multisolve_demo`) at small `(N=10, M=3,
  lambda*=0.1)` runs the full stack and writes artifacts.
- Production run at `(N=20, M=20)` evaluated the 8-point lambda grid. The
  automatic adjacent-row rule did not select a `lambda*` because only
  `lambda=1` satisfied the success/residual/convexity gate, so the completed
  production artifact run used `options.lambda_star_override = 1`.

## Production run

- lambda-grid: `[0.1, 0.3, 1, 3, 6, 10, 14, 20]`
- Anchor gallery: 5 anchors (flat / parab_neg / parab_pos / eig1_neg / eig3_neg)
- Selected lambda*: `1` (`lambda_star_source = override`)
- Number of accepted convex branches at lambda*: `1`
- Output directory: `output/disk_phase2b_multisolve/20260425_163407`
- Provenance note: the production artifacts were generated before the Task 11
  commit while the demo path-bootstrap and completion files were still
  uncommitted; the run summary marks this as a dirty worktree state.

## Phase 2 acceptance gate

The main spec section 7.2 Phase 2 acceptance is ">= 2 distinct convex
solutions separated by L2 distance > 1e-3 at some lambda* in [0.1, 20]".

- If accepted_clusters >= 2: gate passed; proceed to Phase 3.
- If accepted_clusters == 1: rerun the demo with a different lambda* via
  `options.lambda_star_override`; sweep manually if needed.
- If accepted_clusters == 0: investigate Newton / homotopy diagnostics.

This run has `accepted_clusters == 1`, so the Phase 2b machinery is complete,
but the multiplicity gate still needs parameter tuning before claiming two
accepted convex branches.

Phase 3 (Lane-Emden baseline comparison) is the next plan.
