# Disk RHS lambda^2(1+(-u)^q)^2 Branch Probe

Temporary probe only. The equation for this run is `det(D2u)=lambda^2*(1+(-u)^q)^2` on `B(0,1)` with zero Dirichlet boundary data. It is not the production Phase 2b equation `det(D2u)=lambda*(1+u^4)`, and it is not the temporary `exp(-u)` RHS probe.

Production files modified: `0`.

## Design

- Domain: unit disk `B(0,1)`, zero Dirichlet boundary.
- Equation: `det(D2u) = lambda^2*(1+(-u)^q)^2`.
- q: `2`.
- Lambda grid: `1`.
- Solver path: tmp-local residual, Jacobian, Newton loop, and homotopy wrapper in `tmp/production_branch_probe/run_disk_rhs_lambdasq_one_plus_neguq_sq_probe.m`.
- Gallery profile: `low_high_amp_dense`.
- Prolongation mode: `accepted_clusters`.
- Include even-q concave mirror seeds: `0`.
- Two-level spectral workflow: N=6 low-order branch discovery, L2 clustering of accepted cases with `cluster_tol=1.0e-03`, then prolongation of accepted cluster representatives to higher N.
- Accepted non-convex clusters are prolonged intentionally; convexity remains a separate diagnostic.
- Each requested N runs a complete homotopy from `t=1` to `t=0`; this is not diagonal `(N,t)` continuation.
- Accepted gate: `success && final_residual_spec_inf <= 1.0e-08`.
- Final convex means `final_min_hessian_eig >= -1.0e-08`; final concave means `final_max_hessian_eig <= 1.0e-08`; initial convex is reported separately with margin `1.0e-04`.
- Native grid residual and dense-grid residual are diagnostics only, not accepted gates.

- q is integer, so `(-u)^q` remains real even if a numerical iterate has `u>0`; positive-u samples are still reported.

- Even-integer q sign symmetry is exact in 2D: accepted concave solutions are postprocessed as `sign_flipped_convex` solutions via `u_flip=-u`.

## Initial Values

- A. Radial convex ladder uses `u0=abs(lambda)*m*0.5*(r^2-1)`, with `m=[0.25,0.5,0.70,0.75,0.80,0.85,0.90,0.95,1.00,1.05,1.25,1.5,2,3,4,6,8,12,16,24]`.
- A1. Low-amplitude dense profile adds radial multipliers `m=[0.05,0.08,0.10,0.12,0.15,0.18,0.20,0.30,0.35,0.40,0.45,0.55,0.60,0.65]`, low-amplitude convex-filtered eigen centers `m=[0.10,0.15,0.20,0.30,0.50,0.60]`, and four supplementary low-amplitude basin probes. These added anchors are labelled with the `lowamp_` prefix or `low_amplitude` family names.
- A2. High-amplitude dense profile adds radial multipliers `m=[10,14,18,20,28,32,40,48,64]`, high-amplitude convex-filtered eigen centers `m=[12,16,24,32]`, and six supplementary high-amplitude basin probes. These added anchors are labelled with the `highamp_` prefix or `high_amplitude` family names.
- B. Legacy normalized parabola seeds keep empirical absolute amplitudes `a0080` through `a0240`; they are labelled `empirical_absolute_seed` and are not mixed into lambda-scaled official evidence.
- C. Poisson/semi-implicit seeds use this RHS: source `sqrt(2)*abs(lambda)*(1+(-u_ref)^q)`, with convexify metadata recorded.
- D. Lambda-scaled negation seeds add `negdome_uref_c*` anchors from positive Poisson domes and `negtrack9_N*` anchors from the prior accepted concave track 9; they use `evidence_role=lambda_scaled_negation_seed` and count as official lambda-scaled evidence.
- E. Convex-filtered eigen perturbation centers use `abs(lambda)*m*0.5*(r^2-1)` and Hessian-convexity filtering.
- F. Supplementary pure eigen, legacy blend, and large eigen blend probes are marked `evidence_role=basin_probe` and are not mixed into official convex evidence.
- Prolongation rule: after N=6, only accepted cluster representatives are lifted; the raw N=6 gallery is not lifted wholesale.

## Run Parameters

- Lambdas: `1`.
- N grid: `6, 8, 10, 12, 14, 16, 18, 20, 24`.
- M grid: `6, 8, 10, 12, 14, 16, 18, 20, 24`.
- Outputs: `case_results.csv`, `cluster_summary.csv`, `branch_tracking.csv`, `accepted_pairwise_l2.csv`, `history.csv`, `dense_grid_diagnostics.csv`, `sign_flipped_convex_diagnostics.csv`, `symmetry_convex_cluster_summary.csv`, `run_metadata.mat`.

## Summary

- Cases: `266`.
- Spec-accepted cases: `148`.
- Spec-accepted and final-convex cases: `51`.
- Spec-accepted and final-concave cases: `12`.
- Sign-flipped convex cases from accepted concave cases: `12`.
- Spec-accepted and final-convex cases from initially convex anchors: `46`.
- Symmetry-closed convex clusters: `18`.
- Accepted clusters: `71`.
- Accepted clusters with final-convex members: `18`.
- Accepted convex clusters found by lambda/RHS-scaled initially-convex seeds: `2`.
- Accepted convex clusters found by empirical absolute seeds: `0`.
- Accepted convex clusters found by basin probes: `1`.
- Stable accepted-convex branch tracks across requested N values: `2`.

- Stable accepted-concave branch tracks across requested N values: `1`.

## Per-Level Status

| lambda | N | cases | complete-to-t0 | accepted | accepted-convex | accepted-concave | init-convex-accepted-convex | convex clusters | concave clusters | symmetry-closed convex clusters | best spec | best grid | best min Hess | max u | positive-u cases |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 202 | 89 | 89 | 35 | 4 | 30 | 2 | 1 | 2 | 5.206e-16 | 3.107e-04 | 8.866e-01 | 2.468e+00 | 81 |
| 1 | 8 | 12 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 1.469e-14 | 6.034e-05 | 8.872e-01 | 1.230e+00 | 7 |
| 1 | 10 | 8 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 1.534e-15 | 1.475e-08 | 8.854e-01 | 8.267e-01 | 4 |
| 1 | 12 | 8 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 2.873e-14 | 8.852e-09 | 8.854e-01 | 8.392e-01 | 4 |
| 1 | 14 | 8 | 7 | 7 | 2 | 1 | 2 | 2 | 1 | 2 | 9.617e-14 | 1.086e-09 | 8.859e-01 | 8.431e-01 | 4 |
| 1 | 16 | 7 | 7 | 7 | 2 | 1 | 2 | 2 | 1 | 2 | 2.203e-12 | 1.910e-11 | 8.855e-01 | 8.435e-01 | 4 |
| 1 | 18 | 7 | 7 | 7 | 2 | 1 | 2 | 2 | 1 | 2 | 9.163e-16 | 9.135e-13 | 8.853e-01 | 8.425e-01 | 4 |
| 1 | 20 | 7 | 7 | 7 | 2 | 1 | 2 | 2 | 1 | 2 | 3.590e-15 | 2.046e-12 | 8.855e-01 | 8.409e-01 | 4 |
| 1 | 24 | 7 | 7 | 7 | 2 | 1 | 2 | 2 | 1 | 2 | 1.446e-14 | 8.140e-11 | 8.853e-01 | 8.373e-01 | 4 |

N=24 accepted-convex clusters: `2`.
N=24 accepted-concave clusters: `1`.
N=24 symmetry-closed convex clusters: `2`.
N=24 accepted-convex pairwise L2 min/max: `2.02043936999712` / `2.02043936999712`.
Stable accepted-convex tracks to N=24: `2`.
Stable accepted-concave tracks to N=24: `1`.

## Dense Grid Diagnostics

Dense-grid diagnostics were emitted for spec-accepted native cases. They are diagnostics only.

| lambda | N | anchor | dense N | dense M | dense residual | dense min Hess | dense max Hess | dense convex | dense concave | dense min u | dense max u | dense positive-u count |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | `lowamp_radial_abslam_m0080` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_radial_abslam_m0100` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_radial_abslam_m0120` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_radial_abslam_m0150` | 14 | 14 | 6.004e+02 | -9.361e+00 | 1.052e+02 | 0 | 0 | -3.719e-02 | 6.780e-01 | 684 |
| 1 | 6 | `lowamp_radial_abslam_m0180` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_radial_abslam_m0350` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `lowamp_radial_abslam_m0400` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `radial_abslam_m0500` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `lowamp_radial_abslam_m0600` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `radial_abslam_m0700` | 14 | 14 | 2.668e+02 | -1.111e+01 | 2.392e+01 | 0 | 0 | 7.853e-03 | 4.102e-01 | 855 |
| 1 | 6 | `radial_abslam_m0750` | 14 | 14 | 2.668e+02 | -1.111e+01 | 2.392e+01 | 0 | 0 | 7.853e-03 | 4.102e-01 | 855 |
| 1 | 6 | `radial_abslam_m1000` | 14 | 14 | 2.668e+02 | -2.392e+01 | 1.111e+01 | 0 | 0 | -4.102e-01 | -7.853e-03 | 0 |
| 1 | 6 | `radial_abslam_m1500` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m2000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m3000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m4000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m6000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m8000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m10000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `radial_abslam_m12000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m14000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `radial_abslam_m16000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m18000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m20000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `radial_abslam_m24000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m28000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m32000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_radial_abslam_m40000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `legacy_parab_neg_dense_a0080` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `legacy_parab_neg_dense_a0160` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `legacy_parab_neg_dense_a0180` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `legacy_parab_neg_dense_a0200` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `legacy_parab_neg_dense_a0240` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `rhs_poisson_uref0` | 14 | 14 | 2.668e+02 | -1.111e+01 | 2.392e+01 | 0 | 0 | 7.853e-03 | 4.102e-01 | 855 |
| 1 | 6 | `rhs_poisson_fixedpoint_1iter` | 14 | 14 | 3.129e-02 | -1.402e+00 | -8.861e-01 | 0 | 1 | 6.732e-03 | 6.123e-01 | 855 |
| 1 | 6 | `negdome_uref_c0100` | 14 | 14 | 3.129e-02 | -1.402e+00 | -8.861e-01 | 0 | 1 | 6.732e-03 | 6.123e-01 | 855 |
| 1 | 6 | `negdome_uref_c0300` | 14 | 14 | 3.129e-02 | -1.402e+00 | -8.861e-01 | 0 | 1 | 6.732e-03 | 6.123e-01 | 855 |
| 1 | 6 | `negdome_uref_c1000` | 14 | 14 | 3.129e-02 | -1.402e+00 | -8.861e-01 | 0 | 1 | 6.732e-03 | 6.123e-01 | 855 |
| 1 | 6 | `negtrack9_N06` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `negtrack9_N08` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `negtrack9_N10` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `negtrack9_N12` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `negtrack9_N14` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `negtrack9_N16` | 14 | 14 | 3.129e-02 | 8.861e-01 | 1.402e+00 | 1 | 0 | -6.123e-01 | -6.732e-03 | 0 |
| 1 | 6 | `lowamp_convexeig_abslam_m0100_k1_pos_eps00888` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `lowamp_convexeig_abslam_m0100_k3_neg_eps00097` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0150_k1_neg_eps00516` | 14 | 14 | 5.090e+02 | -3.225e+01 | 4.895e+01 | 0 | 0 | -3.040e-02 | 5.174e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0150_k1_pos_eps01333` | 14 | 14 | 5.524e+02 | -3.385e+01 | 1.629e+01 | 0 | 0 | -1.990e-01 | 6.442e-02 | 228 |
| 1 | 6 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00688` | 14 | 14 | 6.004e+02 | -9.361e+00 | 1.052e+02 | 0 | 0 | -3.719e-02 | 6.780e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01777` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `lowamp_convexeig_abslam_m0300_k1_neg_eps01032` | 14 | 14 | 6.004e+02 | -9.361e+00 | 1.052e+02 | 0 | 0 | -3.719e-02 | 6.780e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0500_k1_neg_eps01720` | 14 | 14 | 6.004e+02 | -9.361e+00 | 1.052e+02 | 0 | 0 | -3.719e-02 | 6.780e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0500_k1_pos_eps04445` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `lowamp_convexeig_abslam_m0600_k1_neg_eps02065` | 14 | 14 | 6.004e+02 | -9.361e+00 | 1.052e+02 | 0 | 0 | -3.719e-02 | 6.780e-01 | 684 |
| 1 | 6 | `lowamp_convexeig_abslam_m0600_k1_pos_eps05334` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m0750_k1_pos_eps06668` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m1050_k1_neg_eps03613` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `convexeig_abslam_m1050_k1_pos_eps09335` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m2000_k1_pos_eps17782` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m2000_k4_neg_eps01019` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m2000_k4_pos_eps01019` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k1_neg_eps13766` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k1_pos_eps35566` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k2_neg_eps03889` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k2_pos_eps03889` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k3_neg_eps03894` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k3_pos_eps03905` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k4_neg_eps02038` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m4000_k4_pos_eps02038` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m8000_k1_neg_eps27531` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `convexeig_abslam_m8000_k1_pos_eps71132` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m12000_k1_neg_eps41297` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m12000_k1_pos_eps80000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m16000_k1_neg_eps55063` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m16000_k1_pos_eps80000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps80000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 14 | 14 | 2.324e+04 | -2.302e+02 | 1.008e+02 | 0 | 0 | -3.386e+00 | -5.689e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m32000_k1_neg_eps80000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_convexeig_abslam_m32000_k3_neg_eps31153` | 14 | 14 | 1.046e+07 | -1.939e+04 | 3.595e+04 | 0 | 0 | -9.878e+00 | 8.801e-01 | 56 |
| 1 | 6 | `pure_eig1` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `legacy_nonconvex_blend_a025` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `legacy_nonconvex_blend_a075` | 14 | 14 | 3.309e+02 | -1.194e+01 | 1.319e+02 | 0 | 0 | -2.715e-01 | 2.704e-01 | 342 |
| 1 | 6 | `large_eig_blend_abslam_m2_eig1_a4000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `lowamp_small_eig_blend_m0250_eig1_a1000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `lowamp_small_eig_blend_m0500_eig1_a1000` | 14 | 14 | 7.020e+00 | 1.624e-01 | 1.034e+01 | 1 | 0 | -2.893e+00 | -2.367e-02 | 0 |
| 1 | 6 | `highamp_large_eig_blend_abslam_m8_eig1_a4000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 6 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 14 | 14 | 1.579e+04 | -5.340e+01 | 5.868e+02 | 0 | 0 | -3.022e+00 | -5.092e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster01` | 16 | 16 | 1.033e+03 | -4.173e+01 | 8.101e+01 | 0 | 0 | -1.712e-02 | 6.313e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster02` | 16 | 16 | 1.001e+03 | -1.235e+01 | 1.298e+02 | 0 | 0 | -2.006e-02 | 7.865e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster03` | 16 | 16 | 2.848e+02 | -7.979e+00 | 7.621e+01 | 0 | 0 | -1.431e-02 | 3.816e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster06` | 16 | 16 | 5.380e-01 | 2.557e-01 | 9.442e+00 | 1 | 0 | -2.893e+00 | -1.859e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 1.238e+04 | -1.290e+02 | 1.759e+02 | 0 | 0 | -3.502e+00 | -2.652e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster08` | 16 | 16 | 1.083e+04 | -1.165e+02 | 5.977e+02 | 0 | 0 | -3.223e+00 | -2.450e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster09` | 16 | 16 | 2.329e-03 | -1.375e+00 | -8.855e-01 | 0 | 1 | 5.286e-03 | 6.123e-01 | 1105 |
| 1 | 8 | `rhs_prolong_N06_cluster10` | 16 | 16 | 2.329e-03 | 8.855e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -5.286e-03 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 1.689e+03 | -4.866e+01 | 1.184e+02 | 0 | 0 | -9.386e-03 | 6.802e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 1.527e+03 | -1.822e+01 | 1.555e+02 | 0 | 0 | -1.078e-02 | 8.258e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster03` | 18 | 18 | 4.647e+02 | -2.348e+01 | 1.073e+02 | 0 | 0 | -1.317e-02 | 3.517e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster04` | 18 | 18 | 1.248e-01 | 2.516e-01 | 9.375e+00 | 1 | 0 | -2.893e+00 | -1.498e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 7.755e+03 | -5.802e+01 | 3.036e+02 | 0 | 0 | -3.535e+00 | -3.387e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster06` | 18 | 18 | 9.738e+03 | -6.475e+01 | 6.232e+02 | 0 | 0 | -3.384e+00 | -3.234e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster07` | 18 | 18 | 1.163e-05 | -1.375e+00 | -8.853e-01 | 0 | 1 | 4.261e-03 | 6.123e-01 | 1387 |
| 1 | 10 | `rhs_prolong_N08_cluster08` | 18 | 18 | 1.163e-05 | 8.853e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -4.261e-03 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 2.496e+03 | -5.450e+01 | 1.611e+02 | 0 | 0 | -4.973e-03 | 7.039e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster02` | 20 | 20 | 2.207e+03 | -2.377e+01 | 1.835e+02 | 0 | 0 | -5.660e-03 | 8.392e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 2.435e+02 | -1.429e+01 | 1.493e+02 | 0 | 0 | -6.286e-03 | 4.506e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 8.550e-03 | 2.517e-01 | 9.372e+00 | 1 | 0 | -2.893e+00 | -1.232e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster05` | 20 | 20 | 4.948e+03 | -1.674e+02 | 9.944e+01 | 0 | 0 | -3.564e+00 | -2.052e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster06` | 20 | 20 | 3.052e+03 | -1.663e+02 | 9.978e+01 | 0 | 0 | -3.582e+00 | -2.079e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster07` | 20 | 20 | 1.328e-07 | -1.375e+00 | -8.855e-01 | 0 | 1 | 3.507e-03 | 6.123e-01 | 1701 |
| 1 | 12 | `rhs_prolong_N10_cluster08` | 20 | 20 | 1.120e-07 | 8.855e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -3.507e-03 | 0 |
| 1 | 14 | `rhs_prolong_N12_cluster01` | 22 | 22 | 3.466e+03 | -5.977e+01 | 2.090e+02 | 0 | 0 | -2.995e-03 | 7.161e-01 | 1869 |
| 1 | 14 | `rhs_prolong_N12_cluster02` | 22 | 22 | 3.060e+03 | -2.895e+01 | 2.270e+02 | 0 | 0 | -3.279e-03 | 8.430e-01 | 1869 |
| 1 | 14 | `rhs_prolong_N12_cluster03` | 22 | 22 | 1.456e+03 | -3.824e+01 | 1.948e+02 | 0 | 0 | -2.665e-03 | 4.774e-01 | 1869 |
| 1 | 14 | `rhs_prolong_N12_cluster04` | 22 | 22 | 3.278e-04 | 2.517e-01 | 9.371e+00 | 1 | 0 | -2.893e+00 | -1.032e-02 | 0 |
| 1 | 14 | `rhs_prolong_N12_cluster06` | 22 | 22 | 1.264e+05 | -3.636e+02 | 3.473e+02 | 0 | 0 | -3.386e+00 | -2.139e-02 | 0 |
| 1 | 14 | `rhs_prolong_N12_cluster07` | 22 | 22 | 1.354e-07 | -1.375e+00 | -8.856e-01 | 0 | 1 | 2.936e-03 | 6.123e-01 | 2047 |
| 1 | 14 | `rhs_prolong_N12_cluster08` | 22 | 22 | 6.179e-08 | 8.856e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -2.936e-03 | 0 |
| 1 | 16 | `rhs_prolong_N14_cluster01` | 24 | 24 | 4.613e+03 | -6.473e+01 | 2.623e+02 | 0 | 0 | -2.418e-03 | 7.229e-01 | 2231 |
| 1 | 16 | `rhs_prolong_N14_cluster02` | 24 | 24 | 4.109e+03 | -3.379e+01 | 2.832e+02 | 0 | 0 | -2.629e-03 | 8.432e-01 | 2231 |
| 1 | 16 | `rhs_prolong_N14_cluster03` | 24 | 24 | 2.040e+03 | -4.218e+01 | 2.484e+02 | 0 | 0 | -2.479e-03 | 4.716e-01 | 2231 |
| 1 | 16 | `rhs_prolong_N14_cluster04` | 24 | 24 | 3.419e-05 | 2.518e-01 | 9.371e+00 | 1 | 0 | -2.893e+00 | -8.763e-03 | 0 |
| 1 | 16 | `rhs_prolong_N14_cluster05` | 24 | 24 | 4.397e+04 | -7.549e+02 | 1.279e+02 | 0 | 0 | -3.435e+00 | -1.448e-02 | 0 |
| 1 | 16 | `rhs_prolong_N14_cluster06` | 24 | 24 | 1.529e-06 | -1.375e+00 | -8.853e-01 | 0 | 1 | 2.495e-03 | 6.123e-01 | 2425 |
| 1 | 16 | `rhs_prolong_N14_cluster07` | 24 | 24 | 9.927e-07 | 8.853e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -2.495e-03 | 0 |
| 1 | 18 | `rhs_prolong_N16_cluster01` | 26 | 26 | 5.954e+03 | -6.951e+01 | 3.207e+02 | 0 | 0 | -1.991e-03 | 7.269e-01 | 2730 |
| 1 | 18 | `rhs_prolong_N16_cluster02` | 26 | 26 | 5.373e+03 | -3.832e+01 | 3.448e+02 | 0 | 0 | -2.153e-03 | 8.420e-01 | 2730 |
| 1 | 18 | `rhs_prolong_N16_cluster03` | 26 | 26 | 2.483e+03 | -4.459e+01 | 2.979e+02 | 0 | 0 | -1.773e-03 | 4.693e-01 | 2730 |
| 1 | 18 | `rhs_prolong_N16_cluster04` | 26 | 26 | 2.270e-05 | 2.519e-01 | 9.371e+00 | 1 | 0 | -2.893e+00 | -7.536e-03 | 0 |
| 1 | 18 | `rhs_prolong_N16_cluster05` | 26 | 26 | 4.313e+05 | -5.960e+02 | 7.236e+02 | 0 | 0 | -3.078e+00 | -1.386e-02 | 0 |
| 1 | 18 | `rhs_prolong_N16_cluster06` | 26 | 26 | 1.370e-06 | -1.375e+00 | -8.853e-01 | 0 | 1 | 2.145e-03 | 6.123e-01 | 2835 |
| 1 | 18 | `rhs_prolong_N16_cluster07` | 26 | 26 | 1.433e-06 | 8.853e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -2.145e-03 | 0 |
| 1 | 20 | `rhs_prolong_N18_cluster01` | 28 | 28 | 7.501e+03 | -7.416e+01 | 3.844e+02 | 0 | 0 | -1.665e-03 | 7.292e-01 | 3164 |
| 1 | 20 | `rhs_prolong_N18_cluster02` | 28 | 28 | 6.869e+03 | -4.483e+01 | 4.119e+02 | 0 | 0 | -1.794e-03 | 8.403e-01 | 3164 |
| 1 | 20 | `rhs_prolong_N18_cluster03` | 28 | 28 | 5.585e+03 | -6.369e+01 | 3.703e+02 | 0 | 0 | -1.714e-03 | 5.076e-01 | 3164 |
| 1 | 20 | `rhs_prolong_N18_cluster04` | 28 | 28 | 9.195e-05 | 2.519e-01 | 9.371e+00 | 1 | 0 | -2.893e+00 | -6.549e-03 | 0 |
| 1 | 20 | `rhs_prolong_N18_cluster05` | 28 | 28 | 2.005e+04 | -2.707e+02 | 1.578e+02 | 0 | 0 | -3.452e+00 | -1.118e-02 | 0 |
| 1 | 20 | `rhs_prolong_N18_cluster06` | 28 | 28 | 5.185e-07 | -1.375e+00 | -8.855e-01 | 0 | 1 | 1.865e-03 | 6.123e-01 | 3277 |
| 1 | 20 | `rhs_prolong_N18_cluster07` | 28 | 28 | 2.043e-06 | 8.855e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -1.865e-03 | 0 |
| 1 | 24 | `rhs_prolong_N20_cluster01` | 32 | 32 | 1.127e+04 | -8.326e+01 | 5.275e+02 | 0 | 0 | -1.212e-03 | 7.316e-01 | 4128 |
| 1 | 24 | `rhs_prolong_N20_cluster02` | 32 | 32 | 1.064e+04 | -6.575e+01 | 5.625e+02 | 0 | 0 | -1.298e-03 | 8.365e-01 | 4128 |
| 1 | 24 | `rhs_prolong_N20_cluster03` | 32 | 32 | 1.079e+04 | -6.446e+02 | 6.558e+02 | 0 | 0 | -1.835e-03 | 7.448e-01 | 4128 |
| 1 | 24 | `rhs_prolong_N20_cluster04` | 32 | 32 | 1.073e-04 | 2.517e-01 | 9.371e+00 | 1 | 0 | -2.893e+00 | -5.080e-03 | 0 |
| 1 | 24 | `rhs_prolong_N20_cluster05` | 32 | 32 | 1.046e+04 | -5.314e+02 | 1.898e+02 | 0 | 0 | -3.383e+00 | -8.980e-03 | 0 |
| 1 | 24 | `rhs_prolong_N20_cluster06` | 32 | 32 | 1.030e-05 | -1.375e+00 | -8.853e-01 | 0 | 1 | 1.446e-03 | 6.123e-01 | 4257 |
| 1 | 24 | `rhs_prolong_N20_cluster07` | 32 | 32 | 1.503e-05 | 8.853e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -1.446e-03 | 0 |

N=24 dense-grid follow-up suggestion N=18/20/24: `1`.

## Sign-Flipped Convex Diagnostics

Each row is derived from an accepted concave native solution using the exact even-q 2D symmetry `u_flip=-u`.

| source case | lambda | N | source anchor | source max Hess | flipped spec | flipped grid | flipped min Hess | flipped max Hess | flipped min u | flipped max u | dense residual | dense min Hess |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 1 | 6 | `rhs_poisson_fixedpoint_1iter` | -8.866e-01 | 1.213e-15 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 55 | 1 | 6 | `negdome_uref_c0100` | -8.866e-01 | 1.133e-15 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 56 | 1 | 6 | `negdome_uref_c0300` | -8.866e-01 | 8.083e-16 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 59 | 1 | 6 | `negdome_uref_c1000` | -8.866e-01 | 7.340e-16 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 211 | 1 | 8 | `rhs_prolong_N06_cluster09` | -8.872e-01 | 1.442e-14 | 6.034e-05 | 8.872e-01 | 1.375e+00 | -0.612109 | -0.01778 | 2.329e-03 | 8.855e-01 |
| 221 | 1 | 10 | `rhs_prolong_N08_cluster07` | -8.854e-01 | 1.559e-15 | 1.475e-08 | 8.854e-01 | 1.375e+00 | -0.612202 | -0.0121819 | 1.163e-05 | 8.853e-01 |
| 229 | 1 | 12 | `rhs_prolong_N10_cluster07` | -8.854e-01 | 2.689e-11 | 8.883e-09 | 8.854e-01 | 1.375e+00 | -0.612241 | -0.00886068 | 1.328e-07 | 8.855e-01 |
| 237 | 1 | 14 | `rhs_prolong_N12_cluster07` | -8.859e-01 | 4.939e-11 | 9.476e-10 | 8.859e-01 | 1.375e+00 | -0.612259 | -0.0067317 | 1.354e-07 | 8.856e-01 |
| 244 | 1 | 16 | `rhs_prolong_N14_cluster06` | -8.855e-01 | 1.378e-12 | 7.302e-12 | 8.855e-01 | 1.375e+00 | -0.612268 | -0.00528633 | 1.529e-06 | 8.853e-01 |
| 251 | 1 | 18 | `rhs_prolong_N16_cluster06` | -8.853e-01 | 4.131e-15 | 1.985e-12 | 8.853e-01 | 1.375e+00 | -0.612274 | -0.00426064 | 1.370e-06 | 8.853e-01 |
| 258 | 1 | 20 | `rhs_prolong_N18_cluster06` | -8.855e-01 | 1.793e-15 | 3.177e-13 | 8.855e-01 | 1.375e+00 | -0.612277 | -0.00350669 | 5.185e-07 | 8.855e-01 |
| 265 | 1 | 24 | `rhs_prolong_N20_cluster06` | -8.853e-01 | 1.860e-14 | 1.085e-10 | 8.853e-01 | 1.375e+00 | -0.61228 | -0.00249461 | 1.030e-05 | 8.853e-01 |

## Symmetry-Closed Convex Clusters

These clusters combine directly accepted convex cases with convex cases derived by flipping accepted concave cases.

| lambda | N | cluster | total | direct convex | sign-flipped convex | rep kind | rep source case | rep anchor | rep spec | min Hess | max Hess | u_min | u_max | intra L2 |
|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 1 | 29 | 29 | 0 | `direct_accepted_convex` | 27 | `radial_abslam_m2000` | 1.592e-14 | 2.015e-01 | 9.468e+00 | -2.89021 | -0.100276 | 4.916e-12 |
| 1 | 6 | 2 | 10 | 6 | 4 | `direct_accepted_convex` | 63 | `negtrack9_N12` | 5.206e-16 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 2.703e-16 |
| 1 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 208 | `rhs_prolong_N06_cluster06` | 1.575e-13 | 2.572e-01 | 9.380e+00 | -2.89208 | -0.062773 | 0.000e+00 |
| 1 | 8 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 211 | `signflip_rhs_prolong_N06_cluster09` | 1.442e-14 | 8.872e-01 | 1.375e+00 | -0.612109 | -0.01778 | 8.349e-17 |
| 1 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 218 | `rhs_prolong_N08_cluster04` | 2.940e-14 | 2.513e-01 | 9.370e+00 | -2.89271 | -0.0429289 | 0.000e+00 |
| 1 | 10 | 2 | 2 | 1 | 1 | `direct_accepted_convex` | 222 | `rhs_prolong_N08_cluster08` | 1.534e-15 | 8.854e-01 | 1.375e+00 | -0.612202 | -0.0121819 | 8.142e-18 |
| 1 | 12 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 226 | `rhs_prolong_N10_cluster04` | 2.873e-14 | 2.521e-01 | 9.370e+00 | -2.89297 | -0.031191 | 0.000e+00 |
| 1 | 12 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 229 | `signflip_rhs_prolong_N10_cluster07` | 2.689e-11 | 8.854e-01 | 1.375e+00 | -0.612241 | -0.00886068 | 3.092e-14 |
| 1 | 14 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 234 | `rhs_prolong_N12_cluster04` | 9.617e-14 | 2.523e-01 | 9.370e+00 | -2.89309 | -0.0236802 | 0.000e+00 |
| 1 | 14 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 237 | `signflip_rhs_prolong_N12_cluster07` | 4.939e-11 | 8.859e-01 | 1.375e+00 | -0.612259 | -0.0067317 | 3.031e-14 |
| 1 | 16 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 242 | `rhs_prolong_N14_cluster04` | 4.301e-11 | 2.523e-01 | 9.371e+00 | -2.89316 | -0.018587 | 0.000e+00 |
| 1 | 16 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 244 | `signflip_rhs_prolong_N14_cluster06` | 1.378e-12 | 8.855e-01 | 1.375e+00 | -0.612268 | -0.00528633 | 1.964e-15 |
| 1 | 18 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 249 | `rhs_prolong_N16_cluster04` | 3.605e-11 | 2.518e-01 | 9.371e+00 | -2.89319 | -0.0149757 | 0.000e+00 |
| 1 | 18 | 2 | 2 | 1 | 1 | `direct_accepted_convex` | 252 | `rhs_prolong_N16_cluster07` | 9.163e-16 | 8.853e-01 | 1.375e+00 | -0.612274 | -0.00426064 | 3.356e-16 |
| 1 | 20 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 256 | `rhs_prolong_N18_cluster04` | 4.890e-12 | 2.517e-01 | 9.371e+00 | -2.89322 | -0.0123226 | 0.000e+00 |
| 1 | 20 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 258 | `signflip_rhs_prolong_N18_cluster06` | 1.793e-15 | 8.855e-01 | 1.375e+00 | -0.612277 | -0.00350669 | 9.191e-16 |
| 1 | 24 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 263 | `rhs_prolong_N20_cluster04` | 6.125e-13 | 2.518e-01 | 9.371e+00 | -2.89324 | -0.00876324 | 0.000e+00 |
| 1 | 24 | 2 | 2 | 1 | 1 | `direct_accepted_convex` | 266 | `rhs_prolong_N20_cluster07` | 1.446e-14 | 8.853e-01 | 1.375e+00 | -0.61228 | -0.00249461 | 7.682e-16 |

## Cluster Summary

| lambda | N | cluster | accepted | convex | concave | lambda-scaled init-convex-final-convex | empirical init-convex-final-convex | basin final-convex | rep anchor | rep spec | rep grid | min Hess | max Hess | L2 | u_min | u_max | positive-u count |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 1 | 7 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0120` | 1.605e-14 | 2.055e+01 | -5.452e+00 | 3.834e+01 | 0.470508 | -0.0278118 | 0.516551 | 150 |
| 1 | 6 | 2 | 5 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00688` | 3.602e-14 | 3.074e+01 | -9.264e+00 | 4.382e+01 | 0.582213 | -0.0337653 | 0.677425 | 150 |
| 1 | 6 | 3 | 12 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0400` | 4.395e-14 | 2.835e+01 | -1.202e+01 | 4.554e+01 | 0.291459 | -0.255767 | 0.268275 | 75 |
| 1 | 6 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m0700` | 3.093e-15 | 7.427e+00 | -7.490e+00 | 4.258e+00 | 0.490592 | 0.0307939 | 0.410154 | 175 |
| 1 | 6 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m1000` | 1.999e-11 | 7.427e+00 | -4.258e+00 | 7.490e+00 | 0.490592 | -0.410154 | -0.0307939 | 0 |
| 1 | 6 | 6 | 29 | 29 | 0 | 24 | 0 | 5 | `radial_abslam_m2000` | 1.592e-14 | 2.057e-01 | 2.015e-01 | 9.468e+00 | 2.62898 | -2.89021 | -0.100276 | 0 |
| 1 | 6 | 7 | 8 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 2.524e-13 | 4.836e+02 | -3.633e+01 | 6.404e+01 | 3.96249 | -3.38572 | -0.220036 | 0 |
| 1 | 6 | 8 | 12 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 1.570e-13 | 3.923e+02 | -5.300e+01 | 1.495e+02 | 3.48207 | -3.02235 | -0.196683 | 0 |
| 1 | 6 | 9 | 4 | 0 | 4 | 0 | 0 | 0 | `negdome_uref_c1000` | 7.340e-16 | 3.107e-04 | -1.378e+00 | -8.866e-01 | 0.61022 | 0.0283119 | 0.611839 | 175 |
| 1 | 6 | 10 | 6 | 6 | 0 | 6 | 0 | 0 | `negtrack9_N12` | 5.206e-16 | 3.107e-04 | 8.866e-01 | 1.378e+00 | 0.61022 | -0.611839 | -0.0283119 | 0 |
| 1 | 6 | 11 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0150_k1_pos_eps01333` | 4.222e-11 | 3.116e+01 | -2.765e+01 | 1.184e+01 | 0.206302 | -0.186139 | 0.0412086 | 50 |
| 1 | 6 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_neg_eps31153` | 2.603e-11 | 1.013e+06 | -2.516e+03 | 5.409e+03 | 8.61211 | -9.77659 | 0.802142 | 12 |
| 1 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 7.227e-12 | 2.578e+01 | -7.867e+00 | 6.293e+01 | 0.573913 | -0.0157011 | 0.63277 | 264 |
| 1 | 8 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 7.712e-12 | 3.531e+01 | -1.349e+01 | 7.081e+01 | 0.682595 | -0.0181781 | 0.790019 | 264 |
| 1 | 8 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster03` | 2.258e-13 | 1.821e+01 | -7.979e+00 | 5.874e+01 | 0.437168 | -0.0135883 | 0.381585 | 264 |
| 1 | 8 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster06` | 1.575e-13 | 2.196e-02 | 2.572e-01 | 9.380e+00 | 2.629 | -2.89208 | -0.062773 | 0 |
| 1 | 8 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 5.283e-13 | 6.201e+02 | -8.533e+01 | 6.878e+01 | 4.07872 | -3.50235 | -0.100317 | 0 |
| 1 | 8 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 3.803e-13 | 5.163e+02 | -7.722e+01 | 1.700e+02 | 3.70398 | -3.22276 | -0.0924688 | 0 |
| 1 | 8 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 1.442e-14 | 6.034e-05 | -1.375e+00 | -8.872e-01 | 0.61022 | 0.01778 | 0.612109 | 297 |
| 1 | 8 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster10` | 1.469e-14 | 6.034e-05 | 8.872e-01 | 1.375e+00 | 0.61022 | -0.612109 | -0.01778 | 0 |
| 1 | 10 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 3.368e-13 | 2.945e+01 | -1.083e+01 | 9.222e+01 | 0.617794 | -0.00979704 | 0.680798 | 410 |
| 1 | 10 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 3.075e-13 | 3.843e+01 | -1.823e+01 | 1.022e+02 | 0.717323 | -0.0110629 | 0.826657 | 410 |
| 1 | 10 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 1.082e-11 | 4.569e+01 | -9.180e+00 | 8.655e+01 | 0.406605 | -0.0115549 | 0.351718 | 410 |
| 1 | 10 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster04` | 2.940e-14 | 2.146e-03 | 2.513e-01 | 9.370e+00 | 2.629 | -2.89271 | -0.0429289 | 0 |
| 1 | 10 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 4.889e-13 | 7.400e+02 | -4.884e+01 | 1.163e+02 | 4.1009 | -3.53489 | -0.0918394 | 0 |
| 1 | 10 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 7.508e-13 | 6.680e+02 | -5.899e+01 | 2.233e+02 | 3.90301 | -3.38413 | -0.0877322 | 0 |
| 1 | 10 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster07` | 1.559e-15 | 1.475e-08 | -1.375e+00 | -8.854e-01 | 0.61022 | 0.0121819 | 0.612202 | 451 |
| 1 | 10 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster08` | 1.534e-15 | 1.475e-08 | 8.854e-01 | 1.375e+00 | 0.61022 | -0.612202 | -0.0121819 | 0 |
| 1 | 12 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 5.727e-13 | 3.282e+01 | -1.418e+01 | 1.264e+02 | 0.63961 | -0.00664095 | 0.703923 | 588 |
| 1 | 12 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster02` | 8.471e-13 | 4.149e+01 | -2.361e+01 | 1.385e+02 | 0.730699 | -0.00737891 | 0.839238 | 588 |
| 1 | 12 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 5.177e-13 | 4.130e+01 | -8.811e+00 | 1.191e+02 | 0.511796 | -0.00702492 | 0.455585 | 588 |
| 1 | 12 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 2.873e-14 | 8.959e-05 | 2.521e-01 | 9.370e+00 | 2.629 | -2.89297 | -0.031191 | 0 |
| 1 | 12 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 1.842e-12 | 8.390e+02 | -1.107e+02 | 9.944e+01 | 4.13386 | -3.56435 | -0.0549823 | 0 |
| 1 | 12 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 7.940e-13 | 8.165e+02 | -1.069e+02 | 9.978e+01 | 4.14448 | -3.58166 | -0.0555681 | 0 |
| 1 | 12 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster07` | 2.689e-11 | 8.883e-09 | -1.375e+00 | -8.854e-01 | 0.61022 | 0.00886068 | 0.612241 | 637 |
| 1 | 12 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster08` | 2.690e-11 | 8.852e-09 | 8.854e-01 | 1.375e+00 | 0.61022 | -0.612241 | -0.00886068 | 0 |
| 1 | 14 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster01` | 2.412e-12 | 3.612e+01 | -1.797e+01 | 1.656e+02 | 0.651599 | -0.00478034 | 0.716152 | 798 |
| 1 | 14 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster02` | 2.226e-12 | 4.467e+01 | -2.971e+01 | 1.800e+02 | 0.736042 | -0.00525348 | 0.843091 | 798 |
| 1 | 14 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster03` | 1.558e-12 | 2.380e+01 | -1.152e+01 | 1.532e+02 | 0.542243 | -0.00416557 | 0.479973 | 798 |
| 1 | 14 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster04` | 9.617e-14 | 7.022e-07 | 2.523e-01 | 9.370e+00 | 2.629 | -2.89309 | -0.0236802 | 0 |
| 1 | 14 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster06` | 2.352e-12 | 9.527e+02 | -1.160e+02 | 2.334e+02 | 3.91984 | -3.38555 | -0.0471662 | 0 |
| 1 | 14 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N12_cluster07` | 4.939e-11 | 9.476e-10 | -1.375e+00 | -8.859e-01 | 0.61022 | 0.0067317 | 0.612259 | 855 |
| 1 | 14 | 7 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster08` | 5.051e-11 | 1.086e-09 | 8.859e-01 | 1.375e+00 | 0.61022 | -0.612259 | -0.0067317 | 0 |
| 1 | 16 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster01` | 2.161e-12 | 3.940e+01 | -2.220e+01 | 2.098e+02 | 0.658688 | -0.00359845 | 0.723057 | 1040 |
| 1 | 16 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster02` | 8.819e-13 | 4.797e+01 | -3.653e+01 | 2.267e+02 | 0.738013 | -0.00392378 | 0.843485 | 1040 |
| 1 | 16 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster03` | 1.197e-12 | 5.235e+01 | -1.583e+01 | 2.010e+02 | 0.541048 | -0.00380713 | 0.475539 | 1040 |
| 1 | 16 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster04` | 4.301e-11 | 1.853e-08 | 2.523e-01 | 9.371e+00 | 2.629 | -2.89316 | -0.018587 | 0 |
| 1 | 16 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster05` | 7.684e-12 | 1.099e+03 | -3.698e+02 | 1.279e+02 | 3.99125 | -3.43455 | -0.0320199 | 0 |
| 1 | 16 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N14_cluster06` | 1.378e-12 | 7.302e-12 | -1.375e+00 | -8.855e-01 | 0.61022 | 0.00528633 | 0.612268 | 1105 |
| 1 | 16 | 7 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster07` | 2.203e-12 | 1.910e-11 | 8.855e-01 | 1.375e+00 | 0.61022 | -0.612268 | -0.00528633 | 0 |
| 1 | 18 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster01` | 2.384e-12 | 4.269e+01 | -2.689e+01 | 2.590e+02 | 0.663114 | -0.00280346 | 0.727136 | 1314 |
| 1 | 18 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster02` | 2.915e-12 | 5.136e+01 | -4.410e+01 | 2.787e+02 | 0.738461 | -0.00303924 | 0.842458 | 1314 |
| 1 | 18 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster03` | 1.359e-12 | 2.708e+01 | -1.692e+01 | 2.393e+02 | 0.545061 | -0.00245223 | 0.474829 | 1314 |
| 1 | 18 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster04` | 3.605e-11 | 1.074e-09 | 2.518e-01 | 9.371e+00 | 2.629 | -2.89319 | -0.0149757 | 0 |
| 1 | 18 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster05` | 4.776e-11 | 1.109e+03 | -2.315e+02 | 5.001e+02 | 3.56624 | -3.07781 | -0.0266613 | 0 |
| 1 | 18 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N16_cluster06` | 4.131e-15 | 1.985e-12 | -1.375e+00 | -8.853e-01 | 0.61022 | 0.00426064 | 0.612274 | 1387 |
| 1 | 18 | 7 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster07` | 9.163e-16 | 9.135e-13 | 8.853e-01 | 1.375e+00 | 0.61022 | -0.612274 | -0.00426064 | 0 |
| 1 | 20 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster01` | 3.929e-12 | 4.599e+01 | -3.203e+01 | 3.134e+02 | 0.665992 | -0.00224413 | 0.729614 | 1620 |
| 1 | 20 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster02` | 3.214e-12 | 5.483e+01 | -5.240e+01 | 3.360e+02 | 0.738193 | -0.00242209 | 0.840864 | 1620 |
| 1 | 20 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster03` | 4.108e-12 | 6.296e+01 | -2.853e+01 | 3.045e+02 | 0.560391 | -0.00236956 | 0.507913 | 1620 |
| 1 | 20 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster04` | 4.890e-12 | 3.473e-10 | 2.517e-01 | 9.371e+00 | 2.629 | -2.89322 | -0.0123226 | 0 |
| 1 | 20 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster05` | 7.664e-12 | 1.382e+03 | -1.879e+02 | 1.578e+02 | 4.03515 | -3.45215 | -0.0216777 | 0 |
| 1 | 20 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N18_cluster06` | 1.793e-15 | 3.177e-13 | -1.375e+00 | -8.855e-01 | 0.61022 | 0.00350669 | 0.612277 | 1701 |
| 1 | 20 | 7 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster07` | 3.590e-15 | 2.046e-12 | 8.855e-01 | 1.375e+00 | 0.61022 | -0.612277 | -0.00350669 | 0 |
| 1 | 24 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster01` | 7.869e-12 | 5.261e+01 | -4.369e+01 | 4.373e+02 | 0.669242 | -0.0015297 | 0.732065 | 2328 |
| 1 | 24 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster02` | 6.679e-12 | 6.194e+01 | -7.123e+01 | 4.666e+02 | 0.736839 | -0.00164063 | 0.837295 | 2328 |
| 1 | 24 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster03` | 8.457e-12 | 2.253e+02 | -3.771e+02 | 5.578e+02 | 0.764257 | -0.00246978 | 0.743985 | 2328 |
| 1 | 24 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster04` | 6.125e-13 | 4.148e-10 | 2.518e-01 | 9.371e+00 | 2.629 | -2.89324 | -0.00876324 | 0 |
| 1 | 24 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster05` | 2.155e-11 | 9.095e+02 | -3.116e+02 | 1.898e+02 | 3.98006 | -3.38277 | -0.0156832 | 0 |
| 1 | 24 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N20_cluster06` | 1.860e-14 | 1.085e-10 | -1.375e+00 | -8.853e-01 | 0.61022 | 0.00249461 | 0.61228 | 2425 |
| 1 | 24 | 7 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster07` | 1.446e-14 | 8.140e-11 | 8.853e-01 | 1.375e+00 | 0.61022 | -0.61228 | -0.00249461 | 0 |

## Branch Tracking

| lambda | track | N | cluster | stable | stable convex | stable concave | rep final convex | rep final concave | rep anchor | distance to track rep | L2 | min Hess | max Hess | max u | positive-u count | init-convex-final-convex |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0120` | 0.000e+00 | 0.470508 | -5.452e+00 | 3.834e+01 | 5.166e-01 | 150 | 0 |
| 1 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00688` | 0.000e+00 | 0.582213 | -9.264e+00 | 4.382e+01 | 6.774e-01 | 150 | 0 |
| 1 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0400` | 0.000e+00 | 0.291459 | -1.202e+01 | 4.554e+01 | 2.683e-01 | 75 | 0 |
| 1 | 4 | 6 | 4 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m0700` | 0.000e+00 | 0.490592 | -7.490e+00 | 4.258e+00 | 4.102e-01 | 175 | 0 |
| 1 | 5 | 6 | 5 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m1000` | 0.000e+00 | 0.490592 | -4.258e+00 | 7.490e+00 | -3.079e-02 | 0 | 0 |
| 1 | 6 | 6 | 6 | 1 | 1 | 0 | 1 | 0 | `radial_abslam_m2000` | 0.000e+00 | 2.62898 | 2.015e-01 | 9.468e+00 | -1.003e-01 | 0 | 24 |
| 1 | 6 | 8 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster06` | 3.790e-05 | 2.629 | 2.572e-01 | 9.380e+00 | -6.277e-02 | 0 | 1 |
| 1 | 6 | 10 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster04` | 3.827e-05 | 2.629 | 2.513e-01 | 9.370e+00 | -4.293e-02 | 0 | 1 |
| 1 | 6 | 12 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster04` | 3.826e-05 | 2.629 | 2.521e-01 | 9.370e+00 | -3.119e-02 | 0 | 1 |
| 1 | 6 | 14 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N12_cluster04` | 3.826e-05 | 2.629 | 2.523e-01 | 9.370e+00 | -2.368e-02 | 0 | 1 |
| 1 | 6 | 16 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N14_cluster04` | 3.826e-05 | 2.629 | 2.523e-01 | 9.371e+00 | -1.859e-02 | 0 | 1 |
| 1 | 6 | 18 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N16_cluster04` | 3.826e-05 | 2.629 | 2.518e-01 | 9.371e+00 | -1.498e-02 | 0 | 1 |
| 1 | 6 | 20 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N18_cluster04` | 3.826e-05 | 2.629 | 2.517e-01 | 9.371e+00 | -1.232e-02 | 0 | 1 |
| 1 | 6 | 24 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N20_cluster04` | 3.826e-05 | 2.629 | 2.518e-01 | 9.371e+00 | -8.763e-03 | 0 | 1 |
| 1 | 7 | 6 | 7 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 0.000e+00 | 3.96249 | -3.633e+01 | 6.404e+01 | -2.200e-01 | 0 | 0 |
| 1 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 0.000e+00 | 3.48207 | -5.300e+01 | 1.495e+02 | -1.967e-01 | 0 | 0 |
| 1 | 9 | 6 | 9 | 1 | 0 | 1 | 0 | 1 | `negdome_uref_c1000` | 0.000e+00 | 0.61022 | -1.378e+00 | -8.866e-01 | 6.118e-01 | 175 | 0 |
| 1 | 9 | 8 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N06_cluster09` | 7.628e-07 | 0.61022 | -1.375e+00 | -8.872e-01 | 6.121e-01 | 297 | 0 |
| 1 | 9 | 10 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N08_cluster07` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.854e-01 | 6.122e-01 | 451 | 0 |
| 1 | 9 | 12 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N10_cluster07` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.854e-01 | 6.122e-01 | 637 | 0 |
| 1 | 9 | 14 | 6 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N12_cluster07` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.859e-01 | 6.123e-01 | 855 | 0 |
| 1 | 9 | 16 | 6 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N14_cluster06` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.855e-01 | 6.123e-01 | 1105 | 0 |
| 1 | 9 | 18 | 6 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N16_cluster06` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.853e-01 | 6.123e-01 | 1387 | 0 |
| 1 | 9 | 20 | 6 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N18_cluster06` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.855e-01 | 6.123e-01 | 1701 | 0 |
| 1 | 9 | 24 | 6 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N20_cluster06` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.853e-01 | 6.123e-01 | 2425 | 0 |
| 1 | 10 | 6 | 10 | 1 | 1 | 0 | 1 | 0 | `negtrack9_N12` | 0.000e+00 | 0.61022 | 8.866e-01 | 1.378e+00 | -2.831e-02 | 0 | 6 |
| 1 | 10 | 8 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster10` | 7.628e-07 | 0.61022 | 8.872e-01 | 1.375e+00 | -1.778e-02 | 0 | 1 |
| 1 | 10 | 10 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster08` | 7.786e-07 | 0.61022 | 8.854e-01 | 1.375e+00 | -1.218e-02 | 0 | 1 |
| 1 | 10 | 12 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster08` | 7.786e-07 | 0.61022 | 8.854e-01 | 1.375e+00 | -8.861e-03 | 0 | 1 |
| 1 | 10 | 14 | 7 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N12_cluster08` | 7.786e-07 | 0.61022 | 8.859e-01 | 1.375e+00 | -6.732e-03 | 0 | 1 |
| 1 | 10 | 16 | 7 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N14_cluster07` | 7.786e-07 | 0.61022 | 8.855e-01 | 1.375e+00 | -5.286e-03 | 0 | 1 |
| 1 | 10 | 18 | 7 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N16_cluster07` | 7.786e-07 | 0.61022 | 8.853e-01 | 1.375e+00 | -4.261e-03 | 0 | 1 |
| 1 | 10 | 20 | 7 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N18_cluster07` | 7.786e-07 | 0.61022 | 8.855e-01 | 1.375e+00 | -3.507e-03 | 0 | 1 |
| 1 | 10 | 24 | 7 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N20_cluster07` | 7.786e-07 | 0.61022 | 8.853e-01 | 1.375e+00 | -2.495e-03 | 0 | 1 |
| 1 | 11 | 6 | 11 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0150_k1_pos_eps01333` | 0.000e+00 | 0.206302 | -2.765e+01 | 1.184e+01 | 4.121e-02 | 50 | 0 |
| 1 | 12 | 6 | 12 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_neg_eps31153` | 0.000e+00 | 8.61211 | -2.516e+03 | 5.409e+03 | 8.021e-01 | 12 | 0 |
| 1 | 13 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 0.000e+00 | 0.573913 | -7.867e+00 | 6.293e+01 | 6.328e-01 | 264 | 0 |
| 1 | 14 | 8 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 0.000e+00 | 0.682595 | -1.349e+01 | 7.081e+01 | 7.900e-01 | 264 | 0 |
| 1 | 15 | 8 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster03` | 0.000e+00 | 0.437168 | -7.979e+00 | 5.874e+01 | 3.816e-01 | 264 | 0 |
| 1 | 16 | 8 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 0.000e+00 | 4.07872 | -8.533e+01 | 6.878e+01 | -1.003e-01 | 0 | 0 |
| 1 | 17 | 8 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 0.000e+00 | 3.70398 | -7.722e+01 | 1.700e+02 | -9.247e-02 | 0 | 0 |
| 1 | 18 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 0.000e+00 | 0.617794 | -1.083e+01 | 9.222e+01 | 6.808e-01 | 410 | 0 |
| 1 | 19 | 10 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 0.000e+00 | 0.717323 | -1.823e+01 | 1.022e+02 | 8.267e-01 | 410 | 0 |
| 1 | 20 | 10 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 0.000e+00 | 0.406605 | -9.180e+00 | 8.655e+01 | 3.517e-01 | 410 | 0 |
| 1 | 21 | 10 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 0.000e+00 | 4.1009 | -4.884e+01 | 1.163e+02 | -9.184e-02 | 0 | 0 |
| 1 | 22 | 10 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 0.000e+00 | 3.90301 | -5.899e+01 | 2.233e+02 | -8.773e-02 | 0 | 0 |
| 1 | 23 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 0.000e+00 | 0.63961 | -1.418e+01 | 1.264e+02 | 7.039e-01 | 588 | 0 |
| 1 | 24 | 12 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster02` | 0.000e+00 | 0.730699 | -2.361e+01 | 1.385e+02 | 8.392e-01 | 588 | 0 |
| 1 | 25 | 12 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 0.000e+00 | 0.511796 | -8.811e+00 | 1.191e+02 | 4.556e-01 | 588 | 0 |
| 1 | 26 | 12 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 0.000e+00 | 4.13386 | -1.107e+02 | 9.944e+01 | -5.498e-02 | 0 | 0 |
| 1 | 27 | 12 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 0.000e+00 | 4.14448 | -1.069e+02 | 9.978e+01 | -5.557e-02 | 0 | 0 |
| 1 | 28 | 14 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster01` | 0.000e+00 | 0.651599 | -1.797e+01 | 1.656e+02 | 7.162e-01 | 798 | 0 |
| 1 | 29 | 14 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster02` | 0.000e+00 | 0.736042 | -2.971e+01 | 1.800e+02 | 8.431e-01 | 798 | 0 |
| 1 | 30 | 14 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster03` | 0.000e+00 | 0.542243 | -1.152e+01 | 1.532e+02 | 4.800e-01 | 798 | 0 |
| 1 | 31 | 14 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N12_cluster06` | 0.000e+00 | 3.91984 | -1.160e+02 | 2.334e+02 | -4.717e-02 | 0 | 0 |
| 1 | 32 | 16 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster01` | 0.000e+00 | 0.658688 | -2.220e+01 | 2.098e+02 | 7.231e-01 | 1040 | 0 |
| 1 | 33 | 16 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster02` | 0.000e+00 | 0.738013 | -3.653e+01 | 2.267e+02 | 8.435e-01 | 1040 | 0 |
| 1 | 34 | 16 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster03` | 0.000e+00 | 0.541048 | -1.583e+01 | 2.010e+02 | 4.755e-01 | 1040 | 0 |
| 1 | 35 | 16 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N14_cluster05` | 0.000e+00 | 3.99125 | -3.698e+02 | 1.279e+02 | -3.202e-02 | 0 | 0 |
| 1 | 36 | 18 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster01` | 0.000e+00 | 0.663114 | -2.689e+01 | 2.590e+02 | 7.271e-01 | 1314 | 0 |
| 1 | 37 | 18 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster02` | 0.000e+00 | 0.738461 | -4.410e+01 | 2.787e+02 | 8.425e-01 | 1314 | 0 |
| 1 | 38 | 18 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster03` | 0.000e+00 | 0.545061 | -1.692e+01 | 2.393e+02 | 4.748e-01 | 1314 | 0 |
| 1 | 39 | 18 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N16_cluster05` | 0.000e+00 | 3.56624 | -2.315e+02 | 5.001e+02 | -2.666e-02 | 0 | 0 |
| 1 | 40 | 20 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster01` | 0.000e+00 | 0.665992 | -3.203e+01 | 3.134e+02 | 7.296e-01 | 1620 | 0 |
| 1 | 41 | 20 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster02` | 0.000e+00 | 0.738193 | -5.240e+01 | 3.360e+02 | 8.409e-01 | 1620 | 0 |
| 1 | 42 | 20 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster03` | 0.000e+00 | 0.560391 | -2.853e+01 | 3.045e+02 | 5.079e-01 | 1620 | 0 |
| 1 | 43 | 20 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N18_cluster05` | 0.000e+00 | 4.03515 | -1.879e+02 | 1.578e+02 | -2.168e-02 | 0 | 0 |
| 1 | 44 | 24 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster01` | 0.000e+00 | 0.669242 | -4.369e+01 | 4.373e+02 | 7.321e-01 | 2328 | 0 |
| 1 | 45 | 24 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster02` | 0.000e+00 | 0.736839 | -7.123e+01 | 4.666e+02 | 8.373e-01 | 2328 | 0 |
| 1 | 46 | 24 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster03` | 0.000e+00 | 0.764257 | -3.771e+02 | 5.578e+02 | 7.440e-01 | 2328 | 0 |
| 1 | 47 | 24 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N20_cluster05` | 0.000e+00 | 3.98006 | -3.116e+02 | 1.898e+02 | -1.568e-02 | 0 | 0 |
