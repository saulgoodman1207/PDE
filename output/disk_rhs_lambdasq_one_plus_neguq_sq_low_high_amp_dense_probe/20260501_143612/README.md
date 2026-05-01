# Disk RHS lambda^2(1+(-u)^q)^2 Branch Probe

Temporary probe only. The equation for this run is `det(D2u)=lambda^2*(1+(-u)^q)^2` on `B(0,1)` with zero Dirichlet boundary data. It is not the production Phase 2b equation `det(D2u)=lambda*(1+u^4)`, and it is not the temporary `exp(-u)` RHS probe.

Production files modified: `0`.

## Design

- Domain: unit disk `B(0,1)`, zero Dirichlet boundary.
- Equation: `det(D2u) = lambda^2*(1+(-u)^q)^2`.
- q: `2`.
- Lambda grid: `0.3, 0.5, 0.7, 0.85, 1`.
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

- Lambdas: `0.3, 0.5, 0.7, 0.85, 1`.
- N grid: `6, 8, 10, 12`.
- M grid: `6, 8, 10, 12`.
- Outputs: `case_results.csv`, `cluster_summary.csv`, `branch_tracking.csv`, `accepted_pairwise_l2.csv`, `history.csv`, `dense_grid_diagnostics.csv`, `sign_flipped_convex_diagnostics.csv`, `symmetry_convex_cluster_summary.csv`, `run_metadata.mat`.

## Summary

- Cases: `1109`.
- Spec-accepted cases: `512`.
- Spec-accepted and final-convex cases: `97`.
- Spec-accepted and final-concave cases: `44`.
- Sign-flipped convex cases from accepted concave cases: `44`.
- Spec-accepted and final-convex cases from initially convex anchors: `83`.
- Symmetry-closed convex clusters: `46`.
- Accepted clusters: `150`.
- Accepted clusters with final-convex members: `30`.
- Accepted convex clusters found by lambda/RHS-scaled initially-convex seeds: `6`.
- Accepted convex clusters found by empirical absolute seeds: `0`.
- Accepted convex clusters found by basin probes: `2`.
- Stable accepted-convex branch tracks across requested N values: `3`.

- Stable accepted-concave branch tracks across requested N values: `3`.

## Per-Level Status

| lambda | N | cases | complete-to-t0 | accepted | accepted-convex | accepted-concave | init-convex-accepted-convex | convex clusters | concave clusters | symmetry-closed convex clusters | best spec | best grid | best min Hess | max u | positive-u cases |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 6 | 196 | 70 | 70 | 3 | 10 | 3 | 2 | 2 | 3 | 1.090e-15 | 2.179e-07 | 2.976e-01 | 1.149e+01 | 94 |
| 0.3 | 8 | 9 | 6 | 6 | 2 | 2 | 1 | 2 | 2 | 3 | 6.709e-17 | 3.384e-08 | 2.976e-01 | 1.150e+01 | 6 |
| 0.3 | 10 | 6 | 5 | 5 | 2 | 2 | 2 | 2 | 2 | 3 | 4.074e-13 | 1.501e-10 | 2.976e-01 | 1.150e+01 | 4 |
| 0.3 | 12 | 5 | 5 | 5 | 2 | 2 | 2 | 2 | 2 | 2 | 4.172e-13 | 1.004e-12 | 2.976e-01 | 1.151e+01 | 3 |
| 0.5 | 6 | 196 | 88 | 88 | 0 | 8 | 0 | 0 | 3 | 3 | 0.000e+00 | 4.768e-06 | 4.408e-01 | 3.126e+00 | 84 |
| 0.5 | 8 | 10 | 7 | 7 | 1 | 2 | 0 | 1 | 1 | 2 | 1.993e-13 | 1.857e-01 | 4.976e-02 | 1.319e+00 | 8 |
| 0.5 | 10 | 5 | 5 | 5 | 1 | 1 | 1 | 1 | 1 | 2 | 2.992e-13 | 1.563e-02 | 2.682e-02 | 3.453e-01 | 3 |
| 0.5 | 12 | 4 | 4 | 4 | 1 | 1 | 1 | 1 | 1 | 2 | 2.025e-13 | 4.560e-04 | 2.847e-02 | 3.482e-01 | 2 |
| 0.7 | 6 | 196 | 80 | 80 | 1 | 2 | 1 | 1 | 2 | 3 | 1.063e-14 | 3.682e-05 | 6.668e-01 | 2.765e+00 | 87 |
| 0.7 | 8 | 10 | 8 | 8 | 2 | 0 | 1 | 2 | 0 | 2 | 9.208e-16 | 6.122e-06 | 6.669e-01 | 1.605e+00 | 6 |
| 0.7 | 10 | 7 | 6 | 6 | 2 | 0 | 2 | 2 | 0 | 2 | 7.331e-16 | 1.340e-08 | 6.664e-01 | 5.059e-01 | 3 |
| 0.7 | 12 | 6 | 5 | 5 | 2 | 0 | 2 | 2 | 0 | 2 | 1.025e-13 | 6.256e-10 | 6.664e-01 | 9.684e-01 | 2 |
| 0.85 | 6 | 196 | 90 | 90 | 34 | 4 | 28 | 1 | 2 | 3 | 1.809e-14 | 3.905e-01 | 7.103e-02 | 2.497e+00 | 83 |
| 0.85 | 8 | 19 | 9 | 9 | 1 | 1 | 1 | 1 | 1 | 2 | 1.416e-13 | 4.274e-02 | 1.566e-01 | 8.790e-01 | 8 |
| 0.85 | 10 | 8 | 6 | 6 | 1 | 1 | 1 | 1 | 1 | 2 | 4.882e-14 | 3.917e-03 | 1.470e-01 | 6.475e-01 | 4 |
| 0.85 | 12 | 6 | 5 | 5 | 1 | 1 | 1 | 1 | 1 | 2 | 8.905e-14 | 1.442e-04 | 1.478e-01 | 6.549e-01 | 3 |
| 1 | 6 | 202 | 89 | 89 | 35 | 4 | 30 | 2 | 1 | 2 | 5.206e-16 | 3.107e-04 | 8.866e-01 | 2.468e+00 | 81 |
| 1 | 8 | 12 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 1.469e-14 | 6.034e-05 | 8.872e-01 | 1.230e+00 | 7 |
| 1 | 10 | 8 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 1.534e-15 | 1.475e-08 | 8.854e-01 | 8.267e-01 | 4 |
| 1 | 12 | 8 | 8 | 8 | 2 | 1 | 2 | 2 | 1 | 2 | 2.873e-14 | 8.852e-09 | 8.854e-01 | 8.392e-01 | 4 |

N=12 accepted-convex clusters: `8`.
N=12 accepted-concave clusters: `5`.
N=12 symmetry-closed convex clusters: `10`.
N=12 accepted-convex pairwise L2 min/max: `2.02043936999182` / `10.1132946532597`.
Stable accepted-convex tracks to N=12: `3`.
Stable accepted-concave tracks to N=12: `3`.

## Dense Grid Diagnostics

Dense-grid diagnostics were emitted for spec-accepted native cases. They are diagnostics only.

| lambda | N | anchor | dense N | dense M | dense residual | dense min Hess | dense max Hess | dense convex | dense concave | dense min u | dense max u | dense positive-u count |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 6 | `lowamp_radial_abslam_m0080` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `lowamp_radial_abslam_m0100` | 14 | 14 | 6.728e-04 | -9.741e+01 | -1.740e-03 | 0 | 1 | 4.003e-03 | 6.123e-01 | 855 |
| 0.3 | 6 | `lowamp_radial_abslam_m0150` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `lowamp_radial_abslam_m0600` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `lowamp_radial_abslam_m0650` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `radial_abslam_m0700` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `radial_abslam_m0750` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `radial_abslam_m0800` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `radial_abslam_m1000` | 14 | 14 | 1.221e-05 | 2.976e-01 | 3.070e-01 | 1 | 0 | -1.521e-01 | -1.810e-03 | 0 |
| 0.3 | 6 | `radial_abslam_m12000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m14000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `radial_abslam_m16000` | 14 | 14 | 6.728e-04 | 1.740e-03 | 9.741e+01 | 1 | 0 | -6.123e-01 | -4.003e-03 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m18000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m20000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `radial_abslam_m24000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m28000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m32000` | 14 | 14 | 6.728e-04 | 1.740e-03 | 9.741e+01 | 1 | 0 | -6.123e-01 | -4.003e-03 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m40000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m48000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_radial_abslam_m64000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `legacy_parab_neg_dense_a0100` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `legacy_parab_neg_dense_a0120` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `rhs_poisson_uref0` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `rhs_poisson_fixedpoint_1iter` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `rhs_poisson_fixedpoint_2iter` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `negdome_uref_c0100` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `negdome_uref_c0300` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `negdome_uref_c0500` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `negdome_uref_c0700` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `negdome_uref_c1000` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps00533` | 14 | 14 | 2.828e+01 | -3.492e+00 | 3.860e+01 | 0 | 0 | -8.024e-02 | 7.877e-02 | 342 |
| 0.3 | 6 | `lowamp_convexeig_abslam_m0300_k1_pos_eps00799` | 14 | 14 | 1.896e+01 | -2.976e+00 | 6.339e+00 | 0 | 0 | 2.178e-03 | 1.113e-01 | 855 |
| 0.3 | 6 | `lowamp_convexeig_abslam_m0500_k1_neg_eps00516` | 14 | 14 | 4.476e+01 | -2.553e+00 | 2.927e+01 | 0 | 0 | -9.858e-03 | 1.768e-01 | 684 |
| 0.3 | 6 | `lowamp_convexeig_abslam_m0500_k1_pos_eps01333` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `lowamp_convexeig_abslam_m0600_k1_pos_eps01600` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `convexeig_abslam_m0750_k1_pos_eps02000` | 14 | 14 | 4.093e-02 | -1.337e+01 | -4.108e-03 | 0 | 1 | 1.874e-03 | 1.787e-01 | 855 |
| 0.3 | 6 | `convexeig_abslam_m8000_k1_pos_eps21339` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k1_pos_eps32009` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k2_neg_eps03500` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k2_pos_eps03500` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k3_neg_eps03505` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k3_pos_eps03515` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k4_neg_eps01834` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m12000_k4_pos_eps01834` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k1_pos_eps42679` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k2_neg_eps04667` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k2_pos_eps04667` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k3_neg_eps04673` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k3_pos_eps04686` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k4_neg_eps02445` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m16000_k4_pos_eps02445` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps24778` | 14 | 14 | 6.728e-04 | -9.741e+01 | -1.740e-03 | 0 | 1 | 4.003e-03 | 6.123e-01 | 855 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k1_pos_eps64019` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k2_neg_eps07001` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k2_pos_eps07001` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k3_neg_eps07009` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k3_pos_eps07029` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k4_neg_eps03668` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m24000_k4_pos_eps03668` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k2_neg_eps09334` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k2_pos_eps09334` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k3_neg_eps09346` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k3_pos_eps09373` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k4_neg_eps04890` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_convexeig_abslam_m32000_k4_pos_eps04890` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `large_eig_blend_abslam_m2_eig1_a4000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_large_eig_blend_abslam_m8_eig1_a4000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 14 | 14 | 1.152e+02 | -5.715e-01 | 4.382e+01 | 0 | 0 | -1.151e+01 | -8.977e-02 | 0 |
| 0.3 | 6 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 14 | 14 | 1.152e+02 | -4.382e+01 | 5.715e-01 | 0 | 0 | 8.977e-02 | 1.151e+01 | 855 |
| 0.5 | 6 | `lowamp_radial_abslam_m0100` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `lowamp_radial_abslam_m0120` | 14 | 14 | 1.276e+02 | -4.311e+00 | 4.930e+01 | 0 | 0 | -1.672e-02 | 3.006e-01 | 684 |
| 0.5 | 6 | `lowamp_radial_abslam_m0150` | 14 | 14 | 1.180e+02 | -1.572e+01 | 2.313e+01 | 0 | 0 | -1.399e-02 | 2.350e-01 | 684 |
| 0.5 | 6 | `lowamp_radial_abslam_m0450` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `radial_abslam_m0500` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `lowamp_radial_abslam_m0600` | 14 | 14 | 7.924e+01 | -5.845e+00 | 6.460e+01 | 0 | 0 | -1.341e-01 | 1.319e-01 | 342 |
| 0.5 | 6 | `lowamp_radial_abslam_m0650` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `radial_abslam_m0700` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `radial_abslam_m0750` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `radial_abslam_m4000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `radial_abslam_m6000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `radial_abslam_m8000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m10000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `radial_abslam_m12000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m14000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `radial_abslam_m16000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m18000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m20000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `radial_abslam_m24000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m28000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m32000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m40000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m48000` | 14 | 14 | 1.115e+05 | -5.051e+02 | 2.204e+02 | 0 | 0 | -7.354e+00 | -1.229e-01 | 0 |
| 0.5 | 6 | `highamp_radial_abslam_m64000` | 14 | 14 | 1.115e+05 | -5.051e+02 | 2.204e+02 | 0 | 0 | -7.354e+00 | -1.229e-01 | 0 |
| 0.5 | 6 | `legacy_parab_neg_dense_a0120` | 14 | 14 | 1.354e+02 | -8.059e+00 | 1.677e+01 | 0 | 0 | -3.179e-02 | 9.793e-02 | 627 |
| 0.5 | 6 | `legacy_parab_neg_dense_a0140` | 14 | 14 | 7.924e+01 | -5.845e+00 | 6.460e+01 | 0 | 0 | -1.341e-01 | 1.319e-01 | 342 |
| 0.5 | 6 | `legacy_parab_neg_dense_a0160` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `legacy_parab_neg_dense_a0180` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `rhs_poisson_uref0` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `rhs_poisson_fixedpoint_1iter` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `rhs_poisson_fixedpoint_2iter` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `negdome_uref_c0100` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `negdome_uref_c0300` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `negdome_uref_c0500` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `negdome_uref_c0700` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `negdome_uref_c1000` | 14 | 14 | 5.463e+01 | -5.048e+00 | 1.077e+01 | 0 | 0 | 3.674e-03 | 1.884e-01 | 855 |
| 0.5 | 6 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00172` | 14 | 14 | 1.570e-02 | -1.339e+02 | -5.715e-03 | 0 | 1 | 5.932e-03 | 8.759e-01 | 855 |
| 0.5 | 6 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00516` | 14 | 14 | 1.276e+02 | -4.311e+00 | 4.930e+01 | 0 | 0 | -1.672e-02 | 3.006e-01 | 684 |
| 0.5 | 6 | `lowamp_convexeig_abslam_m0500_k1_neg_eps00860` | 14 | 14 | 1.276e+02 | -4.311e+00 | 4.930e+01 | 0 | 0 | -1.672e-02 | 3.006e-01 | 684 |
| 0.5 | 6 | `convexeig_abslam_m1050_k1_neg_eps01806` | 14 | 14 | 2.856e-04 | -5.345e-01 | -4.885e-01 | 0 | 1 | 3.061e-03 | 2.603e-01 | 855 |
| 0.5 | 6 | `convexeig_abslam_m2000_k1_pos_eps08891` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k1_pos_eps17782` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k2_neg_eps01945` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k2_pos_eps01945` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k3_neg_eps01947` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k3_pos_eps01953` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k4_neg_eps01019` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m4000_k4_pos_eps01019` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k1_pos_eps35566` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k2_neg_eps03889` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k2_pos_eps03889` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k3_neg_eps03894` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k3_pos_eps03905` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k4_neg_eps02038` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `convexeig_abslam_m8000_k4_pos_eps02038` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k1_neg_eps20648` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k1_pos_eps53349` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k2_neg_eps05834` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k2_pos_eps05834` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k3_neg_eps05841` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k3_pos_eps05858` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k4_neg_eps03056` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m12000_k4_pos_eps03056` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k1_neg_eps27531` | 14 | 14 | 1.228e-01 | -2.401e+01 | -7.407e-03 | 0 | 1 | 3.192e-03 | 3.106e-01 | 855 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k1_pos_eps71132` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k2_neg_eps07778` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k2_pos_eps07778` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k3_neg_eps07788` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k3_pos_eps07810` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k4_neg_eps04075` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m16000_k4_pos_eps04075` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps41297` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 14 | 14 | 1.115e+05 | -5.051e+02 | 2.204e+02 | 0 | 0 | -7.354e+00 | -1.229e-01 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k2_neg_eps11668` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k2_pos_eps11668` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k3_neg_eps11682` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k3_pos_eps11716` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k4_neg_eps06113` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m24000_k4_pos_eps06113` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m32000_k1_neg_eps55063` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 14 | 14 | 1.115e+05 | -5.051e+02 | 2.204e+02 | 0 | 0 | -7.354e+00 | -1.229e-01 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m32000_k4_neg_eps08150` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_convexeig_abslam_m32000_k4_pos_eps08150` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `large_eig_blend_abslam_m2_eig1_a4000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `lowamp_small_eig_blend_m0500_eig1_a1000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_large_eig_blend_abslam_m8_eig1_a4000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.5 | 6 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 14 | 14 | 3.961e+01 | -2.901e-01 | 2.545e+01 | 0 | 0 | -6.738e+00 | -5.288e-02 | 0 |
| 0.7 | 6 | `lowamp_radial_abslam_m0080` | 14 | 14 | 1.419e-01 | -1.586e+02 | -1.437e-02 | 0 | 1 | 7.791e-03 | 1.106e+00 | 855 |
| 0.7 | 6 | `lowamp_radial_abslam_m0100` | 14 | 14 | 2.613e+02 | -6.169e+00 | 7.023e+01 | 0 | 0 | -2.410e-02 | 4.349e-01 | 684 |
| 0.7 | 6 | `lowamp_radial_abslam_m0120` | 14 | 14 | 2.364e+02 | -2.217e+01 | 3.291e+01 | 0 | 0 | -2.007e-02 | 3.382e-01 | 684 |
| 0.7 | 6 | `lowamp_radial_abslam_m0150` | 14 | 14 | 2.364e+02 | -2.217e+01 | 3.291e+01 | 0 | 0 | -2.007e-02 | 3.382e-01 | 684 |
| 0.7 | 6 | `lowamp_radial_abslam_m0450` | 14 | 14 | 2.670e+02 | -1.132e+01 | 2.354e+01 | 0 | 0 | -4.469e-02 | 1.378e-01 | 627 |
| 0.7 | 6 | `lowamp_radial_abslam_m0550` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `lowamp_radial_abslam_m0600` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `lowamp_radial_abslam_m0650` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `radial_abslam_m0700` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `radial_abslam_m1050` | 14 | 14 | 2.487e-03 | 6.667e-01 | 8.052e-01 | 1 | 0 | -3.807e-01 | -4.393e-03 | 0 |
| 0.7 | 6 | `radial_abslam_m3000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m4000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m6000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m8000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m10000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m12000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m14000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m16000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m18000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m20000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `radial_abslam_m24000` | 14 | 14 | 3.762e+04 | -8.236e+01 | 9.071e+02 | 0 | 0 | -4.651e+00 | -7.800e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m28000` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m32000` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m40000` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m48000` | 14 | 14 | 3.762e+04 | -8.236e+01 | 9.071e+02 | 0 | 0 | -4.651e+00 | -7.800e-02 | 0 |
| 0.7 | 6 | `highamp_radial_abslam_m64000` | 14 | 14 | 3.762e+04 | -8.236e+01 | 9.071e+02 | 0 | 0 | -4.651e+00 | -7.800e-02 | 0 |
| 0.7 | 6 | `legacy_parab_neg_dense_a0180` | 14 | 14 | 2.670e+02 | -1.132e+01 | 2.354e+01 | 0 | 0 | -4.469e-02 | 1.378e-01 | 627 |
| 0.7 | 6 | `legacy_parab_neg_dense_a0200` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `legacy_parab_neg_dense_a0240` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `rhs_poisson_uref0` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `rhs_poisson_fixedpoint_1iter` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `rhs_poisson_fixedpoint_2iter` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `negdome_uref_c0100` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `negdome_uref_c0300` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00481` | 14 | 14 | 2.364e+02 | -2.217e+01 | 3.291e+01 | 0 | 0 | -2.007e-02 | 3.382e-01 | 684 |
| 0.7 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01244` | 14 | 14 | 2.749e-01 | -3.838e+01 | -1.185e-02 | 0 | 1 | 4.652e-03 | 4.692e-01 | 855 |
| 0.7 | 6 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00722` | 14 | 14 | 2.613e+02 | -6.169e+00 | 7.023e+01 | 0 | 0 | -2.410e-02 | 4.349e-01 | 684 |
| 0.7 | 6 | `lowamp_convexeig_abslam_m0300_k1_pos_eps01866` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `lowamp_convexeig_abslam_m0500_k1_neg_eps01204` | 14 | 14 | 2.613e+02 | -6.169e+00 | 7.023e+01 | 0 | 0 | -2.410e-02 | 4.349e-01 | 684 |
| 0.7 | 6 | `convexeig_abslam_m1050_k1_pos_eps06534` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m2000_k1_pos_eps12447` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k1_pos_eps24896` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k2_neg_eps02722` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k2_pos_eps02722` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k3_neg_eps02726` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k3_pos_eps02734` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k4_neg_eps01426` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m4000_k4_pos_eps01426` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k1_pos_eps49792` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k2_neg_eps05445` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k2_pos_eps05445` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k3_neg_eps05452` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k3_pos_eps05467` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k4_neg_eps02853` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `convexeig_abslam_m8000_k4_pos_eps02853` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k1_neg_eps28908` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k1_pos_eps74689` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k2_neg_eps08167` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k2_pos_eps08167` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k3_neg_eps08178` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k3_pos_eps08201` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k4_neg_eps04279` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m12000_k4_pos_eps04279` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m16000_k1_neg_eps38544` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m16000_k1_pos_eps80000` | 14 | 14 | 3.762e+04 | -8.236e+01 | 9.071e+02 | 0 | 0 | -4.651e+00 | -7.800e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m16000_k4_neg_eps05705` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m16000_k4_pos_eps05705` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps57816` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m32000_k1_neg_eps77088` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 14 | 14 | 3.762e+04 | -8.236e+01 | 9.071e+02 | 0 | 0 | -4.651e+00 | -7.800e-02 | 0 |
| 0.7 | 6 | `pure_eig1` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `legacy_nonconvex_blend_a025` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `legacy_nonconvex_blend_a075` | 14 | 14 | 1.574e+02 | -8.237e+00 | 9.100e+01 | 0 | 0 | -1.884e-01 | 1.861e-01 | 342 |
| 0.7 | 6 | `large_eig_blend_abslam_m2_eig1_a4000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `lowamp_small_eig_blend_m0250_eig1_a1000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `lowamp_small_eig_blend_m0500_eig1_a1000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_large_eig_blend_abslam_m8_eig1_a4000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 14 | 14 | 1.860e+01 | -1.166e-01 | 1.721e+01 | 0 | 0 | -4.622e+00 | -3.664e-02 | 0 |
| 0.7 | 6 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 14 | 14 | 5.396e+04 | -3.512e+02 | 1.534e+02 | 0 | 0 | -5.128e+00 | -8.583e-02 | 0 |
| 0.85 | 6 | `lowamp_radial_abslam_m0080` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0100` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0120` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0150` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0180` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0200` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_radial_abslam_m0400` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `lowamp_radial_abslam_m0450` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `radial_abslam_m0500` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `lowamp_radial_abslam_m0550` | 14 | 14 | 9.365e-03 | -1.061e+00 | -7.863e-01 | 0 | 1 | 5.487e-03 | 4.853e-01 | 855 |
| 0.85 | 6 | `lowamp_radial_abslam_m0600` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `lowamp_radial_abslam_m0650` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `radial_abslam_m0700` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `radial_abslam_m1050` | 14 | 14 | 1.779e+02 | -1.950e+01 | 9.086e+00 | 0 | 0 | -3.370e-01 | -6.497e-03 | 0 |
| 0.85 | 6 | `radial_abslam_m1500` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m2000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m3000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m4000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m6000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m8000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m10000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m12000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m14000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m16000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m18000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m20000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `radial_abslam_m24000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m28000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m32000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m40000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m48000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_radial_abslam_m64000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `legacy_parab_neg_dense_a0180` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `legacy_parab_neg_dense_a0200` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `legacy_parab_neg_dense_a0240` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `negdome_uref_c0700` | 14 | 14 | 1.779e+02 | -9.086e+00 | 1.950e+01 | 0 | 0 | 6.497e-03 | 3.370e-01 | 855 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00292` | 14 | 14 | 4.778e-01 | -5.535e+01 | -1.686e-02 | 0 | 1 | 5.972e-03 | 6.304e-01 | 855 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k2_neg_eps00083` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k2_pos_eps00083` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k3_neg_eps00083` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k3_pos_eps00083` | 14 | 14 | 3.566e+02 | -2.713e+01 | 4.065e+01 | 0 | 0 | -2.499e-02 | 4.229e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k4_neg_eps00043` | 14 | 14 | 2.568e+03 | -2.322e+02 | 3.113e+02 | 0 | 0 | 1.386e-03 | 3.159e-01 | 855 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k4_pos_eps00043` | 14 | 14 | 2.568e+03 | -2.322e+02 | 3.113e+02 | 0 | 0 | 1.386e-03 | 3.159e-01 | 855 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0150_k1_pos_eps01133` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00585` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01511` | 14 | 14 | 4.778e-01 | -5.535e+01 | -1.686e-02 | 0 | 1 | 5.972e-03 | 6.304e-01 | 855 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00877` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0300_k1_pos_eps02266` | 14 | 14 | 2.351e+02 | -1.007e+01 | 1.112e+02 | 0 | 0 | -2.297e-01 | 2.277e-01 | 342 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0500_k1_neg_eps01462` | 14 | 14 | 4.045e+02 | -7.678e+00 | 8.696e+01 | 0 | 0 | -3.022e-02 | 5.476e-01 | 684 |
| 0.85 | 6 | `lowamp_convexeig_abslam_m0600_k1_pos_eps04534` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m0750_k1_pos_eps05668` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m1050_k1_pos_eps07935` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m2000_k1_pos_eps15115` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m2000_k4_neg_eps00866` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m2000_k4_pos_eps00866` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k1_neg_eps11701` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k1_pos_eps30231` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k2_neg_eps03306` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k2_pos_eps03306` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k3_neg_eps03310` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k3_pos_eps03319` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k4_neg_eps01732` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m4000_k4_pos_eps01732` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k1_neg_eps23402` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k1_pos_eps60462` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k2_neg_eps06612` | 14 | 14 | 1.438e+04 | -6.752e+02 | 6.517e+02 | 0 | 0 | -3.691e+00 | -2.881e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k2_pos_eps06612` | 14 | 14 | 1.438e+04 | -6.752e+02 | 6.517e+02 | 0 | 0 | -3.691e+00 | -2.881e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k3_neg_eps06620` | 14 | 14 | 1.410e+04 | -6.567e+02 | 6.406e+02 | 0 | 0 | -3.691e+00 | -2.883e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k3_pos_eps06639` | 14 | 14 | 1.432e+04 | -6.882e+02 | 6.525e+02 | 0 | 0 | -3.691e+00 | -2.882e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k4_neg_eps03464` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `convexeig_abslam_m8000_k4_pos_eps03464` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m12000_k1_neg_eps35103` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m12000_k1_pos_eps80000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m12000_k3_pos_eps09958` | 14 | 14 | 2.292e+05 | -2.375e+03 | 2.084e+03 | 0 | 0 | -4.060e+00 | -3.269e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m16000_k1_neg_eps46804` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m16000_k1_pos_eps80000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps70205` | 14 | 14 | 4.778e-01 | -5.535e+01 | -1.686e-02 | 0 | 1 | 5.972e-03 | 6.304e-01 | 855 |
| 0.85 | 6 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m32000_k1_neg_eps80000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m32000_k3_neg_eps26480` | 14 | 14 | 2.373e+05 | -4.235e+03 | 1.479e+03 | 0 | 0 | -5.498e+00 | -4.485e-02 | 0 |
| 0.85 | 6 | `highamp_convexeig_abslam_m32000_k3_pos_eps26556` | 14 | 14 | 2.417e+05 | -4.133e+03 | 1.450e+03 | 0 | 0 | -5.500e+00 | -4.463e-02 | 0 |
| 0.85 | 6 | `pure_eig1` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `legacy_nonconvex_blend_a025` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `large_eig_blend_abslam_m2_eig1_a4000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `lowamp_small_eig_blend_m0250_eig1_a1000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `lowamp_small_eig_blend_m0500_eig1_a1000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_large_eig_blend_abslam_m8_eig1_a4000` | 14 | 14 | 1.140e+01 | 1.126e-02 | 1.332e+01 | 1 | 0 | -3.636e+00 | -2.919e-02 | 0 |
| 0.85 | 6 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 14 | 14 | 2.389e+04 | -6.566e+01 | 7.225e+02 | 0 | 0 | -3.711e+00 | -6.235e-02 | 0 |
| 0.85 | 6 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 14 | 14 | 3.462e+04 | -2.812e+02 | 1.229e+02 | 0 | 0 | -4.118e+00 | -6.903e-02 | 0 |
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
| 0.3 | 8 | `rhs_prolong_N06_cluster01` | 16 | 16 | 3.383e-02 | -9.043e+00 | -6.737e-03 | 0 | 1 | 1.436e-03 | 1.614e-01 | 1105 |
| 0.3 | 8 | `rhs_prolong_N06_cluster04` | 16 | 16 | 9.774e-07 | 2.976e-01 | 3.069e-01 | 1 | 0 | -1.521e-01 | -1.421e-03 | 0 |
| 0.3 | 8 | `rhs_prolong_N06_cluster05` | 16 | 16 | 2.320e+01 | 1.232e-02 | 4.075e+01 | 1 | 0 | -1.151e+01 | -7.052e-02 | 0 |
| 0.3 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 2.214e+01 | -2.194e+00 | 2.155e+01 | 0 | 0 | -4.059e-03 | 1.053e-01 | 975 |
| 0.3 | 8 | `rhs_prolong_N06_cluster08` | 16 | 16 | 7.049e+01 | -3.288e+00 | 3.486e+01 | 0 | 0 | -5.124e-03 | 1.956e-01 | 975 |
| 0.3 | 8 | `rhs_prolong_N06_cluster09` | 16 | 16 | 2.320e+01 | -4.075e+01 | -1.232e-02 | 0 | 1 | 7.052e-02 | 1.151e+01 | 1105 |
| 0.5 | 8 | `rhs_prolong_N06_cluster02` | 16 | 16 | 2.020e+02 | -5.562e+00 | 5.892e+01 | 0 | 0 | -8.721e-03 | 3.341e-01 | 975 |
| 0.5 | 8 | `rhs_prolong_N06_cluster03` | 16 | 16 | 2.020e+02 | -5.562e+00 | 5.892e+01 | 0 | 0 | -8.721e-03 | 3.341e-01 | 975 |
| 0.5 | 8 | `rhs_prolong_N06_cluster04` | 16 | 16 | 2.271e-05 | -5.339e-01 | -4.885e-01 | 0 | 1 | 2.404e-03 | 2.603e-01 | 1105 |
| 0.5 | 8 | `rhs_prolong_N06_cluster05` | 16 | 16 | 6.293e+01 | -3.707e+00 | 3.625e+01 | 0 | 0 | -6.824e-03 | 1.779e-01 | 975 |
| 0.5 | 8 | `rhs_prolong_N06_cluster06` | 16 | 16 | 7.054e+00 | 4.024e-02 | 2.359e+01 | 1 | 0 | -6.738e+00 | -4.153e-02 | 0 |
| 0.5 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 5.994e+04 | -2.824e+02 | 3.849e+02 | 0 | 0 | -7.582e+00 | -5.647e-02 | 0 |
| 0.5 | 8 | `rhs_prolong_N06_cluster10` | 16 | 16 | 2.271e-05 | -5.339e-01 | -4.885e-01 | 0 | 1 | 2.404e-03 | 2.603e-01 | 1105 |
| 0.7 | 8 | `rhs_prolong_N06_cluster02` | 16 | 16 | 4.177e+02 | -7.992e+00 | 8.450e+01 | 0 | 0 | -1.265e-02 | 4.878e-01 | 975 |
| 0.7 | 8 | `rhs_prolong_N06_cluster03` | 16 | 16 | 4.177e+02 | -7.992e+00 | 8.450e+01 | 0 | 0 | -1.265e-02 | 4.878e-01 | 975 |
| 0.7 | 8 | `rhs_prolong_N06_cluster04` | 16 | 16 | 4.057e+03 | -8.958e+01 | 4.121e+02 | 0 | 0 | -1.218e-01 | 1.010e+00 | 845 |
| 0.7 | 8 | `rhs_prolong_N06_cluster05` | 16 | 16 | 1.279e+02 | -5.304e+00 | 5.149e+01 | 0 | 0 | -9.687e-03 | 2.542e-01 | 975 |
| 0.7 | 8 | `rhs_prolong_N06_cluster06` | 16 | 16 | 1.951e-04 | 6.665e-01 | 8.015e-01 | 1 | 0 | -3.807e-01 | -3.450e-03 | 0 |
| 0.7 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 2.686e+00 | 8.984e-02 | 1.587e+01 | 1 | 0 | -4.622e+00 | -2.878e-02 | 0 |
| 0.7 | 8 | `rhs_prolong_N06_cluster08` | 16 | 16 | 2.548e+04 | -1.791e+02 | 9.224e+02 | 0 | 0 | -4.918e+00 | -3.694e-02 | 0 |
| 0.7 | 8 | `rhs_prolong_N06_cluster09` | 16 | 16 | 2.892e+04 | -1.965e+02 | 2.678e+02 | 0 | 0 | -5.292e+00 | -3.959e-02 | 0 |
| 0.85 | 8 | `rhs_prolong_N06_cluster01` | 16 | 16 | 6.560e+02 | -1.001e+01 | 1.056e+02 | 0 | 0 | -1.601e-02 | 6.215e-01 | 975 |
| 0.85 | 8 | `rhs_prolong_N06_cluster02` | 16 | 16 | 6.560e+02 | -1.001e+01 | 1.056e+02 | 0 | 0 | -1.601e-02 | 6.215e-01 | 975 |
| 0.85 | 8 | `rhs_prolong_N06_cluster03` | 16 | 16 | 1.959e+02 | -6.587e+00 | 6.349e+01 | 0 | 0 | -1.194e-02 | 3.154e-01 | 975 |
| 0.85 | 8 | `rhs_prolong_N06_cluster04` | 16 | 16 | 7.214e-04 | -1.050e+00 | -7.859e-01 | 0 | 1 | 4.309e-03 | 4.853e-01 | 1105 |
| 0.85 | 8 | `rhs_prolong_N06_cluster06` | 16 | 16 | 1.288e+00 | 1.546e-01 | 1.222e+01 | 1 | 0 | -3.636e+00 | -2.293e-02 | 0 |
| 0.85 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 1.850e+04 | -1.574e+02 | 2.146e+02 | 0 | 0 | -4.254e+00 | -3.198e-02 | 0 |
| 0.85 | 8 | `rhs_prolong_N06_cluster08` | 16 | 16 | 1.626e+04 | -1.430e+02 | 7.349e+02 | 0 | 0 | -3.937e+00 | -2.972e-02 | 0 |
| 0.85 | 8 | `rhs_prolong_N06_cluster09` | 16 | 16 | 7.402e+01 | -1.594e+01 | 9.565e+00 | 0 | 0 | 3.489e-03 | 3.343e-01 | 1105 |
| 0.85 | 8 | `rhs_prolong_N06_cluster17` | 16 | 16 | 1.805e+05 | -1.348e+03 | 1.713e+03 | 0 | 0 | -4.045e+00 | -2.258e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster01` | 16 | 16 | 1.033e+03 | -4.173e+01 | 8.101e+01 | 0 | 0 | -1.712e-02 | 6.313e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster02` | 16 | 16 | 1.001e+03 | -1.235e+01 | 1.298e+02 | 0 | 0 | -2.006e-02 | 7.865e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster03` | 16 | 16 | 2.848e+02 | -7.979e+00 | 7.621e+01 | 0 | 0 | -1.431e-02 | 3.816e-01 | 975 |
| 1 | 8 | `rhs_prolong_N06_cluster06` | 16 | 16 | 5.380e-01 | 2.557e-01 | 9.442e+00 | 1 | 0 | -2.893e+00 | -1.859e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster07` | 16 | 16 | 1.238e+04 | -1.290e+02 | 1.759e+02 | 0 | 0 | -3.502e+00 | -2.652e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster08` | 16 | 16 | 1.083e+04 | -1.165e+02 | 5.977e+02 | 0 | 0 | -3.223e+00 | -2.450e-02 | 0 |
| 1 | 8 | `rhs_prolong_N06_cluster09` | 16 | 16 | 2.329e-03 | -1.375e+00 | -8.855e-01 | 0 | 1 | 5.286e-03 | 6.123e-01 | 1105 |
| 1 | 8 | `rhs_prolong_N06_cluster10` | 16 | 16 | 2.329e-03 | 8.855e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -5.286e-03 | 0 |
| 0.3 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 2.745e-02 | -7.130e+00 | -9.398e-03 | 0 | 1 | 1.150e-03 | 1.564e-01 | 1387 |
| 0.3 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 5.595e-09 | 2.976e-01 | 3.069e-01 | 1 | 0 | -1.521e-01 | -1.146e-03 | 0 |
| 0.3 | 10 | `rhs_prolong_N08_cluster03` | 18 | 18 | 3.947e+00 | 1.189e-03 | 4.006e+01 | 1 | 0 | -1.151e+01 | -5.682e-02 | 0 |
| 0.3 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 1.055e+02 | -4.792e+00 | 4.115e+01 | 0 | 0 | -2.705e-03 | 2.016e-01 | 1241 |
| 0.3 | 10 | `rhs_prolong_N08_cluster06` | 18 | 18 | 3.947e+00 | -4.006e+01 | -1.189e-03 | 0 | 1 | 5.682e-02 | 1.151e+01 | 1387 |
| 0.5 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 3.027e+02 | -8.117e+00 | 6.966e+01 | 0 | 0 | -4.611e-03 | 3.450e-01 | 1241 |
| 0.5 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 5.779e-08 | -5.339e-01 | -4.885e-01 | 0 | 1 | 1.938e-03 | 2.603e-01 | 1387 |
| 0.5 | 10 | `rhs_prolong_N08_cluster03` | 18 | 18 | 3.027e+02 | -8.117e+00 | 6.966e+01 | 0 | 0 | -4.611e-03 | 3.450e-01 | 1241 |
| 0.5 | 10 | `rhs_prolong_N08_cluster04` | 18 | 18 | 1.234e+00 | 2.558e-02 | 2.322e+01 | 1 | 0 | -6.738e+00 | -3.346e-02 | 0 |
| 0.5 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 5.770e+03 | -5.952e+02 | 3.099e+02 | 0 | 0 | -7.666e+00 | -7.283e-02 | 0 |
| 0.7 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 6.280e+02 | -1.169e+01 | 1.002e+02 | 0 | 0 | -6.713e-03 | 5.053e-01 | 1241 |
| 0.7 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 5.075e+01 | -2.434e+01 | 7.373e+01 | 0 | 0 | -6.324e-03 | 3.343e-01 | 1241 |
| 0.7 | 10 | `rhs_prolong_N08_cluster04` | 18 | 18 | 7.745e-07 | 6.664e-01 | 8.015e-01 | 1 | 0 | -3.807e-01 | -2.781e-03 | 0 |
| 0.7 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 4.961e-01 | 7.827e-02 | 1.566e+01 | 1 | 0 | -4.622e+00 | -2.319e-02 | 0 |
| 0.7 | 10 | `rhs_prolong_N08_cluster06` | 18 | 18 | 2.274e+04 | -9.889e+01 | 9.692e+02 | 0 | 0 | -5.130e+00 | -4.877e-02 | 0 |
| 0.7 | 10 | `rhs_prolong_N08_cluster07` | 18 | 18 | 2.811e+03 | -4.107e+02 | 2.159e+02 | 0 | 0 | -5.352e+00 | -5.093e-02 | 0 |
| 0.85 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 9.907e+02 | -1.468e+01 | 1.256e+02 | 0 | 0 | -8.532e-03 | 6.468e-01 | 1241 |
| 0.85 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 3.210e+02 | -1.950e+01 | 8.971e+01 | 0 | 0 | -1.095e-02 | 2.919e-01 | 1241 |
| 0.85 | 10 | `rhs_prolong_N08_cluster03` | 18 | 18 | 3.595e-06 | -1.050e+00 | -7.858e-01 | 0 | 1 | 3.473e-03 | 4.853e-01 | 1387 |
| 0.85 | 10 | `rhs_prolong_N08_cluster04` | 18 | 18 | 2.569e-01 | 1.468e-01 | 1.210e+01 | 1 | 0 | -3.637e+00 | -1.847e-02 | 0 |
| 0.85 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 1.816e+03 | -3.262e+02 | 1.732e+02 | 0 | 0 | -4.303e+00 | -4.103e-02 | 0 |
| 0.85 | 10 | `rhs_prolong_N08_cluster06` | 18 | 18 | 1.455e+04 | -7.913e+01 | 7.696e+02 | 0 | 0 | -4.118e+00 | -3.923e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster01` | 18 | 18 | 1.689e+03 | -4.866e+01 | 1.184e+02 | 0 | 0 | -9.386e-03 | 6.802e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster02` | 18 | 18 | 1.527e+03 | -1.822e+01 | 1.555e+02 | 0 | 0 | -1.078e-02 | 8.258e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster03` | 18 | 18 | 4.647e+02 | -2.348e+01 | 1.073e+02 | 0 | 0 | -1.317e-02 | 3.517e-01 | 1241 |
| 1 | 10 | `rhs_prolong_N08_cluster04` | 18 | 18 | 1.248e-01 | 2.516e-01 | 9.375e+00 | 1 | 0 | -2.893e+00 | -1.498e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster05` | 18 | 18 | 7.755e+03 | -5.802e+01 | 3.036e+02 | 0 | 0 | -3.535e+00 | -3.387e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster06` | 18 | 18 | 9.738e+03 | -6.475e+01 | 6.232e+02 | 0 | 0 | -3.384e+00 | -3.234e-02 | 0 |
| 1 | 10 | `rhs_prolong_N08_cluster07` | 18 | 18 | 1.163e-05 | -1.375e+00 | -8.853e-01 | 0 | 1 | 4.261e-03 | 6.123e-01 | 1387 |
| 1 | 10 | `rhs_prolong_N08_cluster08` | 18 | 18 | 1.163e-05 | 8.853e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -4.261e-03 | 0 |
| 0.3 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 2.270e-02 | -6.046e+00 | -1.185e-02 | 0 | 1 | 9.448e-04 | 1.544e-01 | 1701 |
| 0.3 | 12 | `rhs_prolong_N10_cluster02` | 20 | 20 | 7.429e-09 | 2.976e-01 | 3.069e-01 | 1 | 0 | -1.521e-01 | -9.429e-04 | 0 |
| 0.3 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 2.577e-01 | 6.140e-03 | 4.003e+01 | 1 | 0 | -1.151e+01 | -4.675e-02 | 0 |
| 0.3 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 1.515e+02 | -6.227e+00 | 4.829e+01 | 0 | 0 | -1.403e-03 | 2.033e-01 | 1539 |
| 0.3 | 12 | `rhs_prolong_N10_cluster05` | 20 | 20 | 2.577e-01 | -4.003e+01 | -6.140e-03 | 0 | 1 | 4.675e-02 | 1.151e+01 | 1701 |
| 0.5 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 4.351e+02 | -1.055e+01 | 8.178e+01 | 0 | 0 | -2.395e-03 | 3.481e-01 | 1539 |
| 0.5 | 12 | `rhs_prolong_N10_cluster02` | 20 | 20 | 1.090e-08 | -5.339e-01 | -4.885e-01 | 0 | 1 | 1.595e-03 | 2.603e-01 | 1701 |
| 0.5 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 8.089e-02 | 2.839e-02 | 2.321e+01 | 1 | 0 | -6.739e+00 | -2.753e-02 | 0 |
| 0.5 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 1.898e+05 | -4.712e+02 | 2.431e+03 | 0 | 0 | -6.520e+00 | -3.222e-02 | 0 |
| 0.7 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 9.032e+02 | -1.520e+01 | 1.177e+02 | 0 | 0 | -3.495e-03 | 5.106e-01 | 1539 |
| 0.7 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 3.936e-08 | 6.665e-01 | 8.015e-01 | 1 | 0 | -3.807e-01 | -2.289e-03 | 0 |
| 0.7 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 3.283e-02 | 8.009e-02 | 1.566e+01 | 1 | 0 | -4.622e+00 | -1.908e-02 | 0 |
| 0.7 | 12 | `rhs_prolong_N10_cluster05` | 20 | 20 | 6.628e+03 | -2.684e+02 | 1.511e+02 | 0 | 0 | -5.407e+00 | -3.110e-02 | 0 |
| 0.7 | 12 | `rhs_prolong_N10_cluster06` | 20 | 20 | 9.030e+04 | -3.249e+02 | 1.676e+03 | 0 | 0 | -4.505e+00 | -2.236e-02 | 0 |
| 0.85 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 1.427e+03 | -1.911e+01 | 1.478e+02 | 0 | 0 | -4.456e-03 | 6.548e-01 | 1539 |
| 0.85 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 8.420e-08 | -1.050e+00 | -7.859e-01 | 0 | 1 | 2.859e-03 | 4.853e-01 | 1701 |
| 0.85 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 1.722e-02 | 1.480e-01 | 1.209e+01 | 1 | 0 | -3.637e+00 | -1.520e-02 | 0 |
| 0.85 | 12 | `rhs_prolong_N10_cluster05` | 20 | 20 | 5.676e+04 | -2.573e+02 | 1.328e+03 | 0 | 0 | -3.577e+00 | -1.785e-02 | 0 |
| 0.85 | 12 | `rhs_prolong_N10_cluster06` | 20 | 20 | 7.002e+03 | -2.042e+02 | 1.210e+02 | 0 | 0 | -4.328e+00 | -2.478e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster01` | 20 | 20 | 2.496e+03 | -5.450e+01 | 1.611e+02 | 0 | 0 | -4.973e-03 | 7.039e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster02` | 20 | 20 | 2.207e+03 | -2.377e+01 | 1.835e+02 | 0 | 0 | -5.660e-03 | 8.392e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster03` | 20 | 20 | 2.435e+02 | -1.429e+01 | 1.493e+02 | 0 | 0 | -6.286e-03 | 4.506e-01 | 1539 |
| 1 | 12 | `rhs_prolong_N10_cluster04` | 20 | 20 | 8.550e-03 | 2.517e-01 | 9.372e+00 | 1 | 0 | -2.893e+00 | -1.232e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster05` | 20 | 20 | 4.948e+03 | -1.674e+02 | 9.944e+01 | 0 | 0 | -3.564e+00 | -2.052e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster06` | 20 | 20 | 3.052e+03 | -1.663e+02 | 9.978e+01 | 0 | 0 | -3.582e+00 | -2.079e-02 | 0 |
| 1 | 12 | `rhs_prolong_N10_cluster07` | 20 | 20 | 1.328e-07 | -1.375e+00 | -8.855e-01 | 0 | 1 | 3.507e-03 | 6.123e-01 | 1701 |
| 1 | 12 | `rhs_prolong_N10_cluster08` | 20 | 20 | 1.120e-07 | 8.855e-01 | 1.375e+00 | 1 | 0 | -6.123e-01 | -3.507e-03 | 0 |

N=12 dense-grid follow-up suggestion N=18/20/24: `1`.

## Sign-Flipped Convex Diagnostics

Each row is derived from an accepted concave native solution using the exact even-q 2D symmetry `u_flip=-u`.

| source case | lambda | N | source anchor | source max Hess | flipped spec | flipped grid | flipped min Hess | flipped max Hess | flipped min u | flipped max u | dense residual | dense min Hess |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.3 | 6 | `lowamp_radial_abslam_m0080` | -3.002e-02 | 4.198e-14 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 3 | 0.3 | 6 | `lowamp_radial_abslam_m0100` | -7.253e-03 | 7.521e-13 | 1.826e-05 | 7.253e-03 | 2.299e+01 | -0.600922 | -0.0169311 | 6.728e-04 | 1.740e-03 |
| 5 | 0.3 | 6 | `lowamp_radial_abslam_m0150` | -3.002e-02 | 6.860e-14 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 15 | 0.3 | 6 | `lowamp_radial_abslam_m0600` | -3.002e-02 | 9.427e-13 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 19 | 0.3 | 6 | `radial_abslam_m0800` | -3.002e-02 | 2.448e-12 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 46 | 0.3 | 6 | `legacy_parab_neg_dense_a0120` | -3.002e-02 | 2.454e-12 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 93 | 0.3 | 6 | `lowamp_convexeig_abslam_m0500_k1_pos_eps01333` | -3.002e-02 | 2.506e-11 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 101 | 0.3 | 6 | `lowamp_convexeig_abslam_m0600_k1_pos_eps01600` | -3.002e-02 | 6.309e-11 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 109 | 0.3 | 6 | `convexeig_abslam_m0750_k1_pos_eps02000` | -3.002e-02 | 8.371e-17 | 6.583e-04 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 4.093e-02 | 4.108e-03 |
| 164 | 0.3 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps24778` | -7.253e-03 | 3.604e-11 | 1.826e-05 | 7.253e-03 | 2.299e+01 | -0.600922 | -0.0169311 | 6.728e-04 | 1.740e-03 |
| 199 | 0.5 | 6 | `lowamp_radial_abslam_m0100` | -5.234e-02 | 2.659e-15 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 208 | 0.5 | 6 | `lowamp_radial_abslam_m0450` | -5.234e-02 | 2.040e-14 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 212 | 0.5 | 6 | `lowamp_radial_abslam_m0650` | -5.234e-02 | 5.494e-14 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 213 | 0.5 | 6 | `radial_abslam_m0700` | -5.234e-02 | 6.919e-14 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 248 | 0.5 | 6 | `rhs_poisson_uref0` | -5.234e-02 | 7.114e-14 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 256 | 0.5 | 6 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00172` | -2.395e-02 | 5.216e-12 | 3.659e-04 | 2.395e-02 | 3.160e+01 | -0.860277 | -0.0250815 | 1.570e-02 | 5.715e-03 |
| 312 | 0.5 | 6 | `convexeig_abslam_m1050_k1_neg_eps01806` | -4.886e-01 | 5.069e-15 | 4.768e-06 | 4.886e-01 | 5.339e-01 | -0.260134 | -0.0128515 | 2.856e-04 | 4.885e-01 |
| 352 | 0.5 | 6 | `highamp_convexeig_abslam_m16000_k1_neg_eps27531` | -5.234e-02 | 4.797e-16 | 1.932e-03 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 1.228e-01 | 7.407e-03 |
| 394 | 0.7 | 6 | `lowamp_radial_abslam_m0080` | -6.223e-02 | 3.176e-13 | 2.787e-03 | 6.223e-02 | 3.745e+01 | -1.08718 | -0.0329288 | 1.419e-01 | 1.437e-02 |
| 469 | 0.7 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01244` | -7.924e-02 | 4.318e-15 | 4.171e-03 | 7.924e-02 | 9.090e+00 | -0.464693 | -0.0195617 | 2.749e-01 | 1.185e-02 |
| 602 | 0.85 | 6 | `lowamp_radial_abslam_m0550` | -7.866e-01 | 8.753e-16 | 1.196e-04 | 7.866e-01 | 1.051e+00 | -0.485011 | -0.0230616 | 9.365e-03 | 7.863e-01 |
| 648 | 0.85 | 6 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00292` | -1.059e-01 | 7.060e-16 | 6.976e-03 | 1.059e-01 | 1.311e+01 | -0.623944 | -0.0251341 | 4.778e-01 | 1.686e-02 |
| 665 | 0.85 | 6 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01511` | -1.059e-01 | 3.142e-15 | 6.976e-03 | 1.059e-01 | 1.311e+01 | -0.623944 | -0.0251341 | 4.778e-01 | 1.686e-02 |
| 752 | 0.85 | 6 | `highamp_convexeig_abslam_m24000_k1_neg_eps70205` | -1.059e-01 | 4.730e-16 | 6.976e-03 | 1.059e-01 | 1.311e+01 | -0.623944 | -0.0251341 | 4.778e-01 | 1.686e-02 |
| 837 | 1 | 6 | `rhs_poisson_fixedpoint_1iter` | -8.866e-01 | 1.213e-15 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 839 | 1 | 6 | `negdome_uref_c0100` | -8.866e-01 | 1.133e-15 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 840 | 1 | 6 | `negdome_uref_c0300` | -8.866e-01 | 8.083e-16 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 843 | 1 | 6 | `negdome_uref_c1000` | -8.866e-01 | 7.340e-16 | 3.107e-04 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 3.129e-02 | 8.861e-01 |
| 987 | 0.3 | 8 | `rhs_prolong_N06_cluster01` | -3.505e-02 | 8.289e-13 | 3.856e-04 | 3.505e-02 | 2.691e+00 | -0.160949 | -0.00482438 | 3.383e-02 | 6.737e-03 |
| 995 | 0.3 | 8 | `rhs_prolong_N06_cluster09` | -2.388e-02 | 5.021e-13 | 5.738e-01 | 2.388e-02 | 4.013e+01 | -11.502 | -0.23825 | 2.320e+01 | 1.232e-02 |
| 999 | 0.5 | 8 | `rhs_prolong_N06_cluster04` | -4.886e-01 | 2.730e-16 | 7.587e-07 | 4.886e-01 | 5.339e-01 | -0.260239 | -0.00807735 | 2.271e-05 | 4.885e-01 |
| 1005 | 0.5 | 8 | `rhs_prolong_N06_cluster10` | -4.886e-01 | 2.692e-16 | 7.587e-07 | 4.886e-01 | 5.339e-01 | -0.260239 | -0.00807735 | 2.271e-05 | 4.885e-01 |
| 1019 | 0.85 | 8 | `rhs_prolong_N06_cluster04` | -7.868e-01 | 3.231e-15 | 2.101e-05 | 7.868e-01 | 1.050e+00 | -0.485217 | -0.0144877 | 7.214e-04 | 7.859e-01 |
| 1043 | 1 | 8 | `rhs_prolong_N06_cluster09` | -8.872e-01 | 1.442e-14 | 6.034e-05 | 8.872e-01 | 1.375e+00 | -0.612109 | -0.01778 | 2.329e-03 | 8.855e-01 |
| 1047 | 0.3 | 10 | `rhs_prolong_N08_cluster01` | -3.765e-02 | 5.473e-15 | 2.319e-04 | 3.765e-02 | 2.502e+00 | -0.156203 | -0.00328685 | 2.745e-02 | 9.398e-03 |
| 1052 | 0.3 | 10 | `rhs_prolong_N08_cluster06` | -3.158e-03 | 5.153e-13 | 4.706e-02 | 3.158e-03 | 4.002e+01 | -11.5047 | -0.162905 | 3.947e+00 | 1.189e-03 |
| 1054 | 0.5 | 10 | `rhs_prolong_N08_cluster02` | -4.885e-01 | 1.681e-16 | 1.068e-09 | 4.885e-01 | 5.339e-01 | -0.260275 | -0.00553651 | 5.779e-08 | 4.885e-01 |
| 1067 | 0.85 | 10 | `rhs_prolong_N08_cluster03` | -7.859e-01 | 5.632e-16 | 4.345e-08 | 7.859e-01 | 1.050e+00 | -0.485288 | -0.00992799 | 3.595e-06 | 7.858e-01 |
| 1079 | 1 | 10 | `rhs_prolong_N08_cluster07` | -8.854e-01 | 1.559e-15 | 1.475e-08 | 8.854e-01 | 1.375e+00 | -0.612202 | -0.0121819 | 1.163e-05 | 8.853e-01 |
| 1081 | 0.3 | 12 | `rhs_prolong_N10_cluster01` | -3.918e-02 | 1.213e-16 | 1.480e-04 | 3.918e-02 | 2.404e+00 | -0.154309 | -0.00238633 | 2.270e-02 | 1.185e-02 |
| 1085 | 0.3 | 12 | `rhs_prolong_N10_cluster05` | -6.218e-03 | 7.341e-13 | 1.260e-03 | 6.218e-03 | 4.002e+01 | -11.5058 | -0.118351 | 2.577e-01 | 6.140e-03 |
| 1087 | 0.5 | 12 | `rhs_prolong_N10_cluster02` | -4.885e-01 | 1.871e-11 | 3.722e-11 | 4.885e-01 | 5.339e-01 | -0.26029 | -0.00402805 | 1.090e-08 | 4.885e-01 |
| 1098 | 0.85 | 12 | `rhs_prolong_N10_cluster03` | -7.859e-01 | 9.789e-11 | 1.098e-09 | 7.859e-01 | 1.050e+00 | -0.485318 | -0.00722199 | 8.420e-08 | 7.859e-01 |
| 1108 | 1 | 12 | `rhs_prolong_N10_cluster07` | -8.854e-01 | 2.689e-11 | 8.883e-09 | 8.854e-01 | 1.375e+00 | -0.612241 | -0.00886068 | 1.328e-07 | 8.855e-01 |

## Symmetry-Closed Convex Clusters

These clusters combine directly accepted convex cases with convex cases derived by flipping accepted concave cases.

| lambda | N | cluster | total | direct convex | sign-flipped convex | rep kind | rep source case | rep anchor | rep spec | min Hess | max Hess | u_min | u_max | intra L2 |
|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---:|---:|---:|---:|---:|
| 0.3 | 6 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 23 | `radial_abslam_m1000` | 1.552e-15 | 2.976e-01 | 3.069e-01 | -0.152018 | -0.00759627 | 0.000e+00 |
| 0.3 | 6 | 2 | 4 | 2 | 2 | `direct_accepted_convex` | 35 | `radial_abslam_m16000` | 1.090e-15 | 7.253e-03 | 2.299e+01 | -0.600922 | -0.0169311 | 3.353e-11 |
| 0.3 | 6 | 3 | 8 | 0 | 8 | `sign_flipped_accepted_concave` | 109 | `signflip_convexeig_abslam_m0750_k1_pos_eps02000` | 8.371e-17 | 3.002e-02 | 3.167e+00 | -0.177172 | -0.00787386 | 5.473e-11 |
| 0.3 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 990 | `rhs_prolong_N06_cluster04` | 6.709e-17 | 2.976e-01 | 3.069e-01 | -0.152079 | -0.00477505 | 0.000e+00 |
| 0.3 | 8 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 995 | `signflip_rhs_prolong_N06_cluster09` | 5.021e-13 | 2.388e-02 | 4.013e+01 | -11.502 | -0.23825 | 2.698e-15 |
| 0.3 | 8 | 3 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 987 | `signflip_rhs_prolong_N06_cluster01` | 8.289e-13 | 3.505e-02 | 2.691e+00 | -0.160949 | -0.00482438 | 0.000e+00 |
| 0.3 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1048 | `rhs_prolong_N08_cluster02` | 9.968e-11 | 2.976e-01 | 3.069e-01 | -0.1521 | -0.00327323 | 0.000e+00 |
| 0.3 | 10 | 2 | 2 | 1 | 1 | `direct_accepted_convex` | 1049 | `rhs_prolong_N08_cluster03` | 4.074e-13 | 3.158e-03 | 4.002e+01 | -11.5047 | -0.162905 | 2.651e-15 |
| 0.3 | 10 | 3 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1047 | `signflip_rhs_prolong_N08_cluster01` | 5.473e-15 | 3.765e-02 | 2.502e+00 | -0.156203 | -0.00328685 | 0.000e+00 |
| 0.3 | 12 | 1 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 1081 | `signflip_rhs_prolong_N10_cluster01` | 1.213e-16 | 3.918e-02 | 2.404e+00 | -0.154309 | -0.00238633 | 7.409e-04 |
| 0.3 | 12 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 1085 | `signflip_rhs_prolong_N10_cluster05` | 7.341e-13 | 6.218e-03 | 4.002e+01 | -11.5058 | -0.118351 | 2.752e-15 |
| 0.5 | 6 | 1 | 6 | 0 | 6 | `sign_flipped_accepted_concave` | 352 | `signflip_highamp_convexeig_abslam_m16000_k1_neg_eps27531` | 4.797e-16 | 5.234e-02 | 5.687e+00 | -0.307819 | -0.0134139 | 2.213e-14 |
| 0.5 | 6 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 256 | `signflip_lowamp_convexeig_abslam_m0100_k1_neg_eps00172` | 5.216e-12 | 2.395e-02 | 3.160e+01 | -0.860277 | -0.0250815 | 0.000e+00 |
| 0.5 | 6 | 3 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 312 | `signflip_convexeig_abslam_m1050_k1_neg_eps01806` | 5.069e-15 | 4.886e-01 | 5.339e-01 | -0.260134 | -0.0128515 | 0.000e+00 |
| 0.5 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1001 | `rhs_prolong_N06_cluster06` | 1.993e-13 | 4.976e-02 | 2.326e+01 | -6.73568 | -0.140315 | 0.000e+00 |
| 0.5 | 8 | 2 | 2 | 0 | 2 | `sign_flipped_accepted_concave` | 1005 | `signflip_rhs_prolong_N06_cluster10` | 2.692e-16 | 4.886e-01 | 5.339e-01 | -0.260239 | -0.00807735 | 5.906e-18 |
| 0.5 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1056 | `rhs_prolong_N08_cluster04` | 2.992e-13 | 2.682e-02 | 2.320e+01 | -6.73724 | -0.0959422 | 0.000e+00 |
| 0.5 | 10 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1054 | `signflip_rhs_prolong_N08_cluster02` | 1.681e-16 | 4.885e-01 | 5.339e-01 | -0.260275 | -0.00553651 | 0.000e+00 |
| 0.5 | 12 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1088 | `rhs_prolong_N10_cluster03` | 2.025e-13 | 2.847e-02 | 2.320e+01 | -6.73789 | -0.0697027 | 0.000e+00 |
| 0.5 | 12 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1087 | `signflip_rhs_prolong_N10_cluster02` | 1.871e-11 | 4.885e-01 | 5.339e-01 | -0.26029 | -0.00402805 | 0.000e+00 |
| 0.7 | 6 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 416 | `radial_abslam_m1050` | 1.063e-14 | 6.668e-01 | 8.019e-01 | -0.380469 | -0.0184529 | 0.000e+00 |
| 0.7 | 6 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 394 | `signflip_lowamp_radial_abslam_m0080` | 3.176e-13 | 6.223e-02 | 3.745e+01 | -1.08718 | -0.0329288 | 0.000e+00 |
| 0.7 | 6 | 3 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 469 | `signflip_lowamp_convexeig_abslam_m0200_k1_pos_eps01244` | 4.318e-15 | 7.924e-02 | 9.090e+00 | -0.464693 | -0.0195617 | 0.000e+00 |
| 0.7 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1011 | `rhs_prolong_N06_cluster06` | 9.208e-16 | 6.669e-01 | 8.014e-01 | -0.380627 | -0.0115953 | 0.000e+00 |
| 0.7 | 8 | 2 | 1 | 1 | 0 | `direct_accepted_convex` | 1012 | `rhs_prolong_N06_cluster07` | 1.373e-13 | 9.314e-02 | 1.568e+01 | -4.61981 | -0.0972235 | 0.000e+00 |
| 0.7 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1061 | `rhs_prolong_N08_cluster04` | 7.331e-16 | 6.664e-01 | 8.015e-01 | -0.380681 | -0.00794692 | 0.000e+00 |
| 0.7 | 10 | 2 | 1 | 1 | 0 | `direct_accepted_convex` | 1062 | `rhs_prolong_N08_cluster05` | 1.736e-13 | 7.895e-02 | 1.565e+01 | -4.62086 | -0.0664796 | 0.000e+00 |
| 0.7 | 12 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1092 | `rhs_prolong_N10_cluster03` | 4.745e-11 | 6.664e-01 | 8.015e-01 | -0.380704 | -0.00578132 | 0.000e+00 |
| 0.7 | 12 | 2 | 1 | 1 | 0 | `direct_accepted_convex` | 1093 | `rhs_prolong_N10_cluster04` | 1.025e-13 | 8.001e-02 | 1.565e+01 | -4.6213 | -0.0482987 | 0.000e+00 |
| 0.85 | 6 | 1 | 34 | 34 | 0 | `direct_accepted_convex` | 705 | `convexeig_abslam_m1050_k1_pos_eps07935` | 1.809e-14 | 7.103e-02 | 1.221e+01 | -3.63268 | -0.123718 | 8.998e-13 |
| 0.85 | 6 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 602 | `signflip_lowamp_radial_abslam_m0550` | 8.753e-16 | 7.866e-01 | 1.051e+00 | -0.485011 | -0.0230616 | 0.000e+00 |
| 0.85 | 6 | 3 | 3 | 0 | 3 | `sign_flipped_accepted_concave` | 752 | `signflip_highamp_convexeig_abslam_m24000_k1_neg_eps70205` | 4.730e-16 | 1.059e-01 | 1.311e+01 | -0.623944 | -0.0251341 | 4.704e-16 |
| 0.85 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1021 | `rhs_prolong_N06_cluster06` | 1.416e-13 | 1.566e-01 | 1.211e+01 | -3.63509 | -0.0774409 | 0.000e+00 |
| 0.85 | 8 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1019 | `signflip_rhs_prolong_N06_cluster04` | 3.231e-15 | 7.868e-01 | 1.050e+00 | -0.485217 | -0.0144877 | 0.000e+00 |
| 0.85 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1068 | `rhs_prolong_N08_cluster04` | 4.882e-14 | 1.470e-01 | 1.209e+01 | -3.63591 | -0.0529552 | 0.000e+00 |
| 0.85 | 10 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1067 | `signflip_rhs_prolong_N08_cluster03` | 5.632e-16 | 7.859e-01 | 1.050e+00 | -0.485288 | -0.00992799 | 0.000e+00 |
| 0.85 | 12 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1099 | `rhs_prolong_N10_cluster04` | 8.905e-14 | 1.478e-01 | 1.209e+01 | -3.63624 | -0.0384739 | 0.000e+00 |
| 0.85 | 12 | 2 | 1 | 0 | 1 | `sign_flipped_accepted_concave` | 1098 | `signflip_rhs_prolong_N10_cluster03` | 9.789e-11 | 7.859e-01 | 1.050e+00 | -0.485318 | -0.00722199 | 0.000e+00 |
| 1 | 6 | 1 | 29 | 29 | 0 | `direct_accepted_convex` | 811 | `radial_abslam_m2000` | 1.592e-14 | 2.015e-01 | 9.468e+00 | -2.89021 | -0.100276 | 4.916e-12 |
| 1 | 6 | 2 | 10 | 6 | 4 | `direct_accepted_convex` | 847 | `negtrack9_N12` | 5.206e-16 | 8.866e-01 | 1.378e+00 | -0.611839 | -0.0283119 | 2.703e-16 |
| 1 | 8 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1040 | `rhs_prolong_N06_cluster06` | 1.575e-13 | 2.572e-01 | 9.380e+00 | -2.89208 | -0.062773 | 0.000e+00 |
| 1 | 8 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 1043 | `signflip_rhs_prolong_N06_cluster09` | 1.442e-14 | 8.872e-01 | 1.375e+00 | -0.612109 | -0.01778 | 8.349e-17 |
| 1 | 10 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1076 | `rhs_prolong_N08_cluster04` | 2.940e-14 | 2.513e-01 | 9.370e+00 | -2.89271 | -0.0429289 | 0.000e+00 |
| 1 | 10 | 2 | 2 | 1 | 1 | `direct_accepted_convex` | 1080 | `rhs_prolong_N08_cluster08` | 1.534e-15 | 8.854e-01 | 1.375e+00 | -0.612202 | -0.0121819 | 8.142e-18 |
| 1 | 12 | 1 | 1 | 1 | 0 | `direct_accepted_convex` | 1105 | `rhs_prolong_N10_cluster04` | 2.873e-14 | 2.521e-01 | 9.370e+00 | -2.89297 | -0.031191 | 0.000e+00 |
| 1 | 12 | 2 | 2 | 1 | 1 | `sign_flipped_accepted_concave` | 1108 | `signflip_rhs_prolong_N10_cluster07` | 2.689e-11 | 8.854e-01 | 1.375e+00 | -0.612241 | -0.00886068 | 3.092e-14 |

## Cluster Summary

| lambda | N | cluster | accepted | convex | concave | lambda-scaled init-convex-final-convex | empirical init-convex-final-convex | basin final-convex | rep anchor | rep spec | rep grid | min Hess | max Hess | L2 | u_min | u_max | positive-u count |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 6 | 1 | 8 | 0 | 8 | 0 | 0 | 0 | `convexeig_abslam_m0750_k1_pos_eps02000` | 8.371e-17 | 6.583e-04 | -3.167e+00 | -3.002e-02 | 0.166999 | 0.00787386 | 0.177172 | 175 |
| 0.3 | 6 | 2 | 2 | 0 | 2 | 0 | 0 | 0 | `lowamp_radial_abslam_m0100` | 7.521e-13 | 1.826e-05 | -2.299e+01 | -7.253e-03 | 0.458002 | 0.0169311 | 0.600922 | 175 |
| 0.3 | 6 | 3 | 13 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0650` | 1.019e-13 | 5.539e-01 | -2.057e+00 | 1.152e+00 | 0.133618 | 0.00855338 | 0.111338 | 175 |
| 0.3 | 6 | 4 | 1 | 1 | 0 | 1 | 0 | 0 | `radial_abslam_m1000` | 1.552e-15 | 2.179e-07 | 2.976e-01 | 3.069e-01 | 0.155361 | -0.152018 | -0.00759627 | 0 |
| 0.3 | 6 | 5 | 41 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m64000` | 2.765e-13 | 5.158e+00 | -3.282e-01 | 4.037e+01 | 10.2679 | -11.494 | -0.380624 | 0 |
| 0.3 | 6 | 6 | 2 | 2 | 0 | 2 | 0 | 0 | `radial_abslam_m16000` | 1.090e-15 | 1.826e-05 | 7.253e-03 | 2.299e+01 | 0.458002 | -0.600922 | -0.0169311 | 0 |
| 0.3 | 6 | 7 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_pos_eps00533` | 2.320e-15 | 2.423e+00 | -3.517e+00 | 1.331e+01 | 0.0848988 | -0.075627 | 0.0781547 | 75 |
| 0.3 | 6 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0500_k1_neg_eps00516` | 5.531e-14 | 2.154e+00 | -2.530e+00 | 1.190e+01 | 0.152281 | -0.00897321 | 0.176674 | 150 |
| 0.3 | 6 | 9 | 1 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 6.121e-13 | 5.158e+00 | -4.037e+01 | 3.282e-01 | 10.2679 | 0.380624 | 11.494 | 175 |
| 0.5 | 6 | 1 | 6 | 0 | 6 | 0 | 0 | 0 | `highamp_convexeig_abslam_m16000_k1_neg_eps27531` | 4.797e-16 | 1.932e-03 | -5.687e+00 | -5.234e-02 | 0.287823 | 0.0134139 | 0.307819 | 175 |
| 0.5 | 6 | 2 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00516` | 7.243e-15 | 6.201e+00 | -4.271e+00 | 2.011e+01 | 0.258789 | -0.015215 | 0.300355 | 150 |
| 0.5 | 6 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0150` | 1.147e-14 | 4.336e+00 | -2.660e+00 | 1.808e+01 | 0.215072 | -0.0128401 | 0.234613 | 150 |
| 0.5 | 6 | 4 | 11 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m0500` | 2.282e-15 | 1.584e+00 | -3.475e+00 | 1.950e+00 | 0.226036 | 0.0144233 | 0.188447 | 175 |
| 0.5 | 6 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0600` | 8.764e-15 | 6.788e+00 | -5.886e+00 | 2.228e+01 | 0.142196 | -0.126345 | 0.130899 | 75 |
| 0.5 | 6 | 6 | 58 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m10000` | 5.662e-14 | 1.670e+00 | -1.542e-01 | 2.341e+01 | 6.02796 | -6.73105 | -0.224169 | 0 |
| 0.5 | 6 | 7 | 4 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m64000` | 4.606e-12 | 2.284e+03 | -7.902e+01 | 1.401e+02 | 8.59679 | -7.35407 | -0.474776 | 0 |
| 0.5 | 6 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `legacy_parab_neg_dense_a0120` | 8.343e-15 | 7.624e+00 | -5.863e+00 | 1.371e+01 | 0.101328 | -0.0202456 | 0.0912208 | 125 |
| 0.5 | 6 | 9 | 1 | 0 | 1 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00172` | 5.216e-12 | 3.659e-04 | -3.160e+01 | -2.395e-02 | 0.66599 | 0.0250815 | 0.860277 | 175 |
| 0.5 | 6 | 10 | 1 | 0 | 1 | 0 | 0 | 0 | `convexeig_abslam_m1050_k1_neg_eps01806` | 5.069e-15 | 4.768e-06 | -5.339e-01 | -4.886e-01 | 0.264889 | 0.0128515 | 0.260134 | 175 |
| 0.7 | 6 | 1 | 1 | 0 | 1 | 0 | 0 | 0 | `lowamp_radial_abslam_m0080` | 3.176e-13 | 2.787e-03 | -3.745e+01 | -6.223e-02 | 0.859231 | 0.0329288 | 1.08718 | 175 |
| 0.7 | 6 | 2 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00722` | 7.155e-15 | 1.289e+01 | -6.109e+00 | 2.881e+01 | 0.374144 | -0.0219153 | 0.434523 | 150 |
| 0.7 | 6 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0120` | 8.418e-15 | 8.927e+00 | -3.749e+00 | 2.574e+01 | 0.308939 | -0.0183939 | 0.337632 | 150 |
| 0.7 | 6 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0450` | 1.508e-14 | 1.505e+01 | -8.233e+00 | 1.924e+01 | 0.142654 | -0.0284997 | 0.128515 | 125 |
| 0.7 | 6 | 5 | 13 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0600` | 1.416e-14 | 1.348e+01 | -8.295e+00 | 3.140e+01 | 0.20059 | -0.177537 | 0.184648 | 75 |
| 0.7 | 6 | 6 | 1 | 1 | 0 | 1 | 0 | 0 | `radial_abslam_m1050` | 1.063e-14 | 3.682e-05 | 6.668e-01 | 8.019e-01 | 0.385157 | -0.380469 | -0.0184529 | 0 |
| 0.7 | 6 | 7 | 45 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 2.766e-14 | 7.103e-01 | -3.135e-02 | 1.580e+01 | 4.15174 | -4.61669 | -0.155327 | 0 |
| 0.7 | 6 | 8 | 5 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 5.855e-13 | 9.287e+02 | -8.176e+01 | 2.310e+02 | 5.35306 | -4.65097 | -0.301051 | 0 |
| 0.7 | 6 | 9 | 6 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m40000` | 3.147e-13 | 1.110e+03 | -5.509e+01 | 9.751e+01 | 5.99693 | -5.12838 | -0.331671 | 0 |
| 0.7 | 6 | 10 | 1 | 0 | 1 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01244` | 4.318e-15 | 4.171e-03 | -9.090e+00 | -7.924e-02 | 0.428378 | 0.0195617 | 0.464693 | 175 |
| 0.85 | 6 | 1 | 6 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00877` | 2.534e-14 | 2.028e+01 | -7.602e+00 | 3.589e+01 | 0.470718 | -0.0274584 | 0.547093 | 150 |
| 0.85 | 6 | 2 | 7 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0100` | 1.087e-14 | 1.386e+01 | -4.586e+00 | 3.181e+01 | 0.38554 | -0.0228854 | 0.422171 | 150 |
| 0.85 | 6 | 3 | 11 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0650` | 3.307e-14 | 2.015e+01 | -1.014e+01 | 3.839e+01 | 0.245427 | -0.216387 | 0.225915 | 75 |
| 0.85 | 6 | 4 | 1 | 0 | 1 | 0 | 0 | 0 | `lowamp_radial_abslam_m0550` | 8.753e-16 | 1.196e-04 | -1.051e+00 | -7.866e-01 | 0.487907 | 0.0230616 | 0.485011 | 175 |
| 0.85 | 6 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m1050` | 8.203e-11 | 5.032e+00 | -3.494e+00 | 6.176e+00 | 0.403481 | -0.336957 | -0.0254891 | 0 |
| 0.85 | 6 | 6 | 34 | 34 | 0 | 28 | 0 | 6 | `convexeig_abslam_m1050_k1_pos_eps07935` | 1.809e-14 | 3.905e-01 | 7.103e-02 | 1.221e+01 | 3.28217 | -3.63268 | -0.123718 | 0 |
| 0.85 | 6 | 7 | 7 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 3.725e-13 | 7.157e+02 | -4.422e+01 | 7.812e+01 | 4.81724 | -4.11808 | -0.266868 | 0 |
| 0.85 | 6 | 8 | 10 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 3.351e-13 | 5.913e+02 | -6.518e+01 | 1.840e+02 | 4.27324 | -3.71124 | -0.240744 | 0 |
| 0.85 | 6 | 9 | 1 | 0 | 0 | 0 | 0 | 0 | `negdome_uref_c0700` | 2.291e-15 | 5.032e+00 | -6.176e+00 | 3.494e+00 | 0.403481 | 0.0254891 | 0.336957 | 175 |
| 0.85 | 6 | 10 | 3 | 0 | 3 | 0 | 0 | 0 | `highamp_convexeig_abslam_m24000_k1_neg_eps70205` | 4.730e-16 | 6.976e-03 | -1.311e+01 | -1.059e-01 | 0.56477 | 0.0251341 | 0.623944 | 175 |
| 0.85 | 6 | 11 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0100_k4_neg_eps00043` | 1.055e-11 | 2.429e+02 | -1.852e+01 | 4.554e+01 | 0.347284 | 0.0108406 | 0.313988 | 175 |
| 0.85 | 6 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0100_k4_pos_eps00043` | 1.068e-11 | 2.429e+02 | -1.852e+01 | 4.554e+01 | 0.347284 | 0.0108406 | 0.313988 | 175 |
| 0.85 | 6 | 13 | 1 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k2_neg_eps06612` | 3.887e-13 | 1.455e+03 | -8.228e+01 | 9.519e+01 | 3.30525 | -3.69112 | -0.117343 | 0 |
| 0.85 | 6 | 14 | 1 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k2_pos_eps06612` | 3.251e-13 | 1.455e+03 | -8.228e+01 | 9.519e+01 | 3.30525 | -3.69112 | -0.117343 | 0 |
| 0.85 | 6 | 15 | 1 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k3_neg_eps06620` | 5.500e-11 | 1.513e+03 | -6.193e+01 | 9.501e+01 | 3.30525 | -3.691 | -0.116451 | 0 |
| 0.85 | 6 | 16 | 1 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k3_pos_eps06639` | 5.519e-11 | 1.455e+03 | -8.228e+01 | 9.519e+01 | 3.30525 | -3.69112 | -0.117343 | 0 |
| 0.85 | 6 | 17 | 1 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m12000_k3_pos_eps09958` | 2.219e-13 | 2.191e+04 | -2.345e+02 | 2.778e+02 | 3.52027 | -4.02917 | -0.131631 | 0 |
| 0.85 | 6 | 18 | 1 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_neg_eps26480` | 7.247e-13 | 2.346e+04 | -8.525e+02 | 3.593e+02 | 4.69364 | -5.48911 | -0.189932 | 0 |
| 0.85 | 6 | 19 | 1 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_pos_eps26556` | 8.258e-13 | 2.431e+04 | -7.370e+02 | 3.965e+02 | 4.69364 | -5.5001 | -0.186398 | 0 |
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
| 0.3 | 8 | 1 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 8.289e-13 | 3.856e-04 | -2.691e+00 | -3.505e-02 | 0.158792 | 0.00482438 | 0.160949 | 297 |
| 0.3 | 8 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster04` | 6.709e-17 | 3.384e-08 | 2.976e-01 | 3.069e-01 | 0.155361 | -0.152079 | -0.00477505 | 0 |
| 0.3 | 8 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster05` | 8.867e-13 | 5.738e-01 | 2.388e-02 | 4.013e+01 | 10.268 | -11.502 | -0.23825 | 0 |
| 0.3 | 8 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 6.569e-15 | 1.454e+00 | -2.194e+00 | 1.661e+01 | 0.120919 | -0.00385013 | 0.105334 | 264 |
| 0.3 | 8 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 2.285e-11 | 2.296e+00 | -3.577e+00 | 1.847e+01 | 0.170455 | -0.00467236 | 0.196521 | 264 |
| 0.3 | 8 | 6 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 5.021e-13 | 5.738e-01 | -4.013e+01 | -2.388e-02 | 10.268 | 0.23825 | 11.502 | 297 |
| 0.5 | 8 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 1.005e-11 | 6.654e+00 | -6.055e+00 | 3.135e+01 | 0.291049 | -0.00794519 | 0.335706 | 264 |
| 0.5 | 8 | 2 | 2 | 0 | 2 | 0 | 0 | 0 | `rhs_prolong_N06_cluster10` | 2.692e-16 | 7.587e-07 | -5.339e-01 | -4.886e-01 | 0.264889 | 0.00807735 | 0.260239 | 297 |
| 0.5 | 8 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster05` | 2.210e-14 | 4.115e+00 | -3.707e+00 | 2.794e+01 | 0.204124 | -0.00647422 | 0.177873 | 264 |
| 0.5 | 8 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster06` | 1.993e-13 | 1.857e-01 | 4.976e-02 | 2.326e+01 | 6.028 | -6.73568 | -0.140315 | 0 |
| 0.5 | 8 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 2.540e-12 | 2.905e+03 | -1.869e+02 | 1.495e+02 | 8.81966 | -7.58203 | -0.214252 | 0 |
| 0.7 | 8 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 6.933e-12 | 1.402e+01 | -8.709e+00 | 4.525e+01 | 0.424527 | -0.0115108 | 0.49006 | 264 |
| 0.7 | 8 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster04` | 4.209e-13 | 8.755e+01 | -4.801e+01 | 1.185e+02 | 0.769201 | -0.130289 | 1.02014 | 231 |
| 0.7 | 8 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster05` | 7.673e-14 | 8.308e+00 | -5.304e+00 | 3.969e+01 | 0.291617 | -0.00919315 | 0.254244 | 264 |
| 0.7 | 8 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster06` | 9.208e-16 | 6.122e-06 | 6.669e-01 | 8.014e-01 | 0.385157 | -0.380627 | -0.0115953 | 0 |
| 0.7 | 8 | 5 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 1.373e-13 | 7.861e-02 | 9.314e-02 | 1.568e+01 | 4.15176 | -4.61981 | -0.0972235 | 0 |
| 0.7 | 8 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 1.042e-12 | 1.200e+03 | -1.188e+02 | 2.625e+02 | 5.64591 | -4.91774 | -0.139692 | 0 |
| 0.7 | 8 | 7 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 1.092e-12 | 1.415e+03 | -1.300e+02 | 1.042e+02 | 6.15776 | -5.29199 | -0.150091 | 0 |
| 0.85 | 8 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 6.667e-12 | 2.247e+01 | -1.092e+01 | 5.696e+01 | 0.540347 | -0.0145427 | 0.624381 | 264 |
| 0.85 | 8 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster03` | 6.809e-14 | 1.264e+01 | -6.587e+00 | 4.894e+01 | 0.361622 | -0.0113294 | 0.31544 | 264 |
| 0.85 | 8 | 3 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N06_cluster04` | 3.231e-15 | 2.101e-05 | -1.050e+00 | -7.868e-01 | 0.487907 | 0.0144877 | 0.485217 | 297 |
| 0.85 | 8 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster06` | 1.416e-13 | 4.274e-02 | 1.566e-01 | 1.211e+01 | 3.28219 | -3.63509 | -0.0774409 | 0 |
| 0.85 | 8 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 1.294e-12 | 9.145e+02 | -1.042e+02 | 8.368e+01 | 4.95136 | -4.25372 | -0.121141 | 0 |
| 0.85 | 8 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 7.848e-13 | 7.698e+02 | -9.479e+01 | 2.091e+02 | 4.52219 | -3.93716 | -0.1123 | 0 |
| 0.85 | 8 | 7 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 1.036e-13 | 5.889e+00 | -6.073e+00 | 5.977e+00 | 0.398651 | 0.0125749 | 0.334342 | 297 |
| 0.85 | 8 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster17` | 2.545e-12 | 1.047e+04 | -2.134e+02 | 2.703e+02 | 3.51074 | -4.05033 | -0.0694861 | 0 |
| 1 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 7.227e-12 | 2.578e+01 | -7.867e+00 | 6.293e+01 | 0.573913 | -0.0157011 | 0.63277 | 264 |
| 1 | 8 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 7.712e-12 | 3.531e+01 | -1.349e+01 | 7.081e+01 | 0.682595 | -0.0181781 | 0.790019 | 264 |
| 1 | 8 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster03` | 2.258e-13 | 1.821e+01 | -7.979e+00 | 5.874e+01 | 0.437168 | -0.0135883 | 0.381585 | 264 |
| 1 | 8 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster06` | 1.575e-13 | 2.196e-02 | 2.572e-01 | 9.380e+00 | 2.629 | -2.89208 | -0.062773 | 0 |
| 1 | 8 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 5.283e-13 | 6.201e+02 | -8.533e+01 | 6.878e+01 | 4.07872 | -3.50235 | -0.100317 | 0 |
| 1 | 8 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 3.803e-13 | 5.163e+02 | -7.722e+01 | 1.700e+02 | 3.70398 | -3.22276 | -0.0924688 | 0 |
| 1 | 8 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 1.442e-14 | 6.034e-05 | -1.375e+00 | -8.872e-01 | 0.61022 | 0.01778 | 0.612109 | 297 |
| 1 | 8 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster10` | 1.469e-14 | 6.034e-05 | 8.872e-01 | 1.375e+00 | 0.61022 | -0.612109 | -0.01778 | 0 |
| 0.3 | 10 | 1 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 5.473e-15 | 2.319e-04 | -2.502e+00 | -3.765e-02 | 0.156765 | 0.00328685 | 0.156203 | 451 |
| 0.3 | 10 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 9.968e-11 | 1.501e-10 | 2.976e-01 | 3.069e-01 | 0.155361 | -0.1521 | -0.00327323 | 0 |
| 0.3 | 10 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 4.074e-13 | 4.706e-02 | 3.158e-03 | 4.002e+01 | 10.268 | -11.5047 | -0.162905 | 0 |
| 0.3 | 10 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 3.516e-13 | 2.424e+00 | -4.785e+00 | 2.629e+01 | 0.175877 | -0.00280859 | 0.201794 | 410 |
| 0.3 | 10 | 5 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 5.153e-13 | 4.706e-02 | -4.002e+01 | -3.158e-03 | 10.268 | 0.162905 | 11.5047 | 451 |
| 0.5 | 10 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 1.051e-13 | 7.046e+00 | -8.108e+00 | 4.467e+01 | 0.300835 | -0.00478056 | 0.34534 | 410 |
| 0.5 | 10 | 2 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 1.681e-16 | 1.068e-09 | -5.339e-01 | -4.885e-01 | 0.264889 | 0.00553651 | 0.260275 | 451 |
| 0.5 | 10 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster04` | 2.992e-13 | 1.563e-02 | 2.682e-02 | 2.320e+01 | 6.028 | -6.73724 | -0.0959422 | 0 |
| 0.5 | 10 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 3.244e-12 | 3.410e+03 | -2.131e+02 | 2.013e+02 | 8.87544 | -7.66648 | -0.197528 | 0 |
| 0.7 | 10 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 1.397e-13 | 1.493e+01 | -1.168e+01 | 6.464e+01 | 0.440258 | -0.0069398 | 0.505851 | 410 |
| 0.7 | 10 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 3.313e-13 | 1.282e+01 | -9.484e+00 | 5.777e+01 | 0.350382 | -0.00637756 | 0.33429 | 410 |
| 0.7 | 10 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster04` | 7.331e-16 | 1.340e-08 | 6.664e-01 | 8.015e-01 | 0.385157 | -0.380681 | -0.00794692 | 0 |
| 0.7 | 10 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 1.736e-13 | 6.891e-03 | 7.895e-02 | 1.565e+01 | 4.15176 | -4.62086 | -0.0664796 | 0 |
| 0.7 | 10 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 1.645e-12 | 1.533e+03 | -9.027e+01 | 3.470e+02 | 5.90914 | -5.12988 | -0.132239 | 0 |
| 0.7 | 10 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster07` | 1.571e-12 | 1.662e+03 | -1.472e+02 | 1.402e+02 | 6.19813 | -5.35191 | -0.138165 | 0 |
| 0.85 | 10 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 3.020e-13 | 2.410e+01 | -1.467e+01 | 8.164e+01 | 0.562881 | -0.00879374 | 0.647476 | 410 |
| 0.85 | 10 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 1.343e-11 | 3.168e+01 | -7.691e+00 | 7.234e+01 | 0.337812 | -0.00962743 | 0.291939 | 410 |
| 0.85 | 10 | 3 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 5.632e-16 | 4.345e-08 | -1.050e+00 | -7.859e-01 | 0.487907 | 0.00992799 | 0.485288 | 451 |
| 0.85 | 10 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster04` | 4.882e-14 | 3.917e-03 | 1.470e-01 | 1.209e+01 | 3.28219 | -3.63591 | -0.0529552 | 0 |
| 0.85 | 10 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 8.811e-13 | 1.074e+03 | -1.171e+02 | 1.125e+02 | 4.98512 | -4.3028 | -0.111329 | 0 |
| 0.85 | 10 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 1.061e-12 | 9.883e+02 | -7.218e+01 | 2.756e+02 | 4.74589 | -4.11789 | -0.1064 | 0 |
| 1 | 10 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 3.368e-13 | 2.945e+01 | -1.083e+01 | 9.222e+01 | 0.617794 | -0.00979704 | 0.680798 | 410 |
| 1 | 10 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 3.075e-13 | 3.843e+01 | -1.823e+01 | 1.022e+02 | 0.717323 | -0.0110629 | 0.826657 | 410 |
| 1 | 10 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 1.082e-11 | 4.569e+01 | -9.180e+00 | 8.655e+01 | 0.406605 | -0.0115549 | 0.351718 | 410 |
| 1 | 10 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster04` | 2.940e-14 | 2.146e-03 | 2.513e-01 | 9.370e+00 | 2.629 | -2.89271 | -0.0429289 | 0 |
| 1 | 10 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 4.889e-13 | 7.400e+02 | -4.884e+01 | 1.163e+02 | 4.1009 | -3.53489 | -0.0918394 | 0 |
| 1 | 10 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 7.508e-13 | 6.680e+02 | -5.899e+01 | 2.233e+02 | 3.90301 | -3.38413 | -0.0877322 | 0 |
| 1 | 10 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N08_cluster07` | 1.559e-15 | 1.475e-08 | -1.375e+00 | -8.854e-01 | 0.61022 | 0.0121819 | 0.612202 | 451 |
| 1 | 10 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster08` | 1.534e-15 | 1.475e-08 | 8.854e-01 | 1.375e+00 | 0.61022 | -0.612202 | -0.0121819 | 0 |
| 0.3 | 12 | 1 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 1.213e-16 | 1.480e-04 | -2.404e+00 | -3.918e-02 | 0.156048 | 0.00238633 | 0.154309 | 637 |
| 0.3 | 12 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster02` | 4.172e-13 | 1.004e-12 | 2.976e-01 | 3.069e-01 | 0.155361 | -0.152108 | -0.00238152 | 0 |
| 0.3 | 12 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 1.376e-12 | 1.260e-03 | 6.218e-03 | 4.002e+01 | 10.268 | -11.5058 | -0.118351 | 0 |
| 0.3 | 12 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 8.380e-14 | 2.589e+00 | -6.184e+00 | 3.545e+01 | 0.177849 | -0.0018666 | 0.20329 | 588 |
| 0.3 | 12 | 5 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 7.341e-13 | 1.260e-03 | -4.002e+01 | -6.218e-03 | 10.268 | 0.118351 | 11.5058 | 637 |
| 0.5 | 12 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 1.975e-13 | 7.532e+00 | -1.048e+01 | 6.026e+01 | 0.304414 | -0.00317776 | 0.348151 | 588 |
| 0.5 | 12 | 2 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster02` | 1.871e-11 | 3.722e-11 | -5.339e-01 | -4.885e-01 | 0.264889 | 0.00402805 | 0.26029 | 637 |
| 0.5 | 12 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 2.025e-13 | 4.560e-04 | 2.847e-02 | 2.320e+01 | 6.028 | -6.73789 | -0.0697027 | 0 |
| 0.5 | 12 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 2.361e-11 | 4.080e+03 | -3.120e+02 | 9.367e+02 | 7.27118 | -6.51987 | -0.0901499 | 0 |
| 0.7 | 12 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 3.814e-13 | 1.598e+01 | -1.510e+01 | 8.728e+01 | 0.446068 | -0.00461516 | 0.510664 | 588 |
| 0.7 | 12 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 4.745e-11 | 6.256e-10 | 6.664e-01 | 8.015e-01 | 0.385157 | -0.380704 | -0.00578132 | 0 |
| 0.7 | 12 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 1.025e-13 | 2.271e-04 | 8.001e-02 | 1.565e+01 | 4.15176 | -4.6213 | -0.0482987 | 0 |
| 0.7 | 12 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 3.490e-12 | 1.863e+03 | -1.629e+02 | 1.511e+02 | 6.25031 | -5.40651 | -0.0832074 | 0 |
| 0.7 | 12 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 1.545e-11 | 1.949e+03 | -2.151e+02 | 6.459e+02 | 5.02564 | -4.50457 | -0.0625114 | 0 |
| 0.85 | 12 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 3.206e-13 | 2.587e+01 | -1.898e+01 | 1.104e+02 | 0.571318 | -0.00585287 | 0.654857 | 588 |
| 0.85 | 12 | 2 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 9.789e-11 | 1.098e-09 | -1.050e+00 | -7.859e-01 | 0.487907 | 0.00722199 | 0.485318 | 637 |
| 0.85 | 12 | 3 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 8.905e-14 | 1.442e-04 | 1.478e-01 | 1.209e+01 | 3.28219 | -3.63624 | -0.0384739 | 0 |
| 0.85 | 12 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 1.648e-11 | 1.231e+03 | -1.703e+02 | 5.119e+02 | 3.99306 | -3.57743 | -0.0498628 | 0 |
| 0.85 | 12 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 2.033e-12 | 1.238e+03 | -1.351e+02 | 1.210e+02 | 5.01735 | -4.32841 | -0.0664534 | 0 |
| 1 | 12 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 5.727e-13 | 3.282e+01 | -1.418e+01 | 1.264e+02 | 0.63961 | -0.00664095 | 0.703923 | 588 |
| 1 | 12 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster02` | 8.471e-13 | 4.149e+01 | -2.361e+01 | 1.385e+02 | 0.730699 | -0.00737891 | 0.839238 | 588 |
| 1 | 12 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster03` | 5.177e-13 | 4.130e+01 | -8.811e+00 | 1.191e+02 | 0.511796 | -0.00702492 | 0.455585 | 588 |
| 1 | 12 | 4 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 2.873e-14 | 8.959e-05 | 2.521e-01 | 9.370e+00 | 2.629 | -2.89297 | -0.031191 | 0 |
| 1 | 12 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 1.842e-12 | 8.390e+02 | -1.107e+02 | 9.944e+01 | 4.13386 | -3.56435 | -0.0549823 | 0 |
| 1 | 12 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 7.940e-13 | 8.165e+02 | -1.069e+02 | 9.978e+01 | 4.14448 | -3.58166 | -0.0555681 | 0 |
| 1 | 12 | 7 | 1 | 0 | 1 | 0 | 0 | 0 | `rhs_prolong_N10_cluster07` | 2.689e-11 | 8.883e-09 | -1.375e+00 | -8.854e-01 | 0.61022 | 0.00886068 | 0.612241 | 637 |
| 1 | 12 | 8 | 1 | 1 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster08` | 2.690e-11 | 8.852e-09 | 8.854e-01 | 1.375e+00 | 0.61022 | -0.612241 | -0.00886068 | 0 |

## Branch Tracking

| lambda | track | N | cluster | stable | stable convex | stable concave | rep final convex | rep final concave | rep anchor | distance to track rep | L2 | min Hess | max Hess | max u | positive-u count | init-convex-final-convex |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 1 | `convexeig_abslam_m0750_k1_pos_eps02000` | 0.000e+00 | 0.166999 | -3.167e+00 | -3.002e-02 | 1.772e-01 | 175 | 0 |
| 0.3 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 1 | `lowamp_radial_abslam_m0100` | 0.000e+00 | 0.458002 | -2.299e+01 | -7.253e-03 | 6.009e-01 | 175 | 0 |
| 0.3 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0650` | 0.000e+00 | 0.133618 | -2.057e+00 | 1.152e+00 | 1.113e-01 | 175 | 0 |
| 0.3 | 4 | 6 | 4 | 1 | 1 | 0 | 1 | 0 | `radial_abslam_m1000` | 0.000e+00 | 0.155361 | 2.976e-01 | 3.069e-01 | -7.596e-03 | 0 | 1 |
| 0.3 | 4 | 8 | 2 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster04` | 1.415e-09 | 0.155361 | 2.976e-01 | 3.069e-01 | -4.775e-03 | 0 | 1 |
| 0.3 | 4 | 10 | 2 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster02` | 1.446e-09 | 0.155361 | 2.976e-01 | 3.069e-01 | -3.273e-03 | 0 | 1 |
| 0.3 | 4 | 12 | 2 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster02` | 1.446e-09 | 0.155361 | 2.976e-01 | 3.069e-01 | -2.382e-03 | 0 | 1 |
| 0.3 | 5 | 6 | 5 | 1 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m64000` | 0.000e+00 | 10.2679 | -3.282e-01 | 4.037e+01 | -3.806e-01 | 0 | 0 |
| 0.3 | 5 | 8 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N06_cluster05` | 2.560e-04 | 10.268 | 2.388e-02 | 4.013e+01 | -2.383e-01 | 0 | 0 |
| 0.3 | 5 | 10 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N08_cluster03` | 2.617e-04 | 10.268 | 3.158e-03 | 4.002e+01 | -1.629e-01 | 0 | 1 |
| 0.3 | 5 | 12 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N10_cluster03` | 2.617e-04 | 10.268 | 6.218e-03 | 4.002e+01 | -1.184e-01 | 0 | 1 |
| 0.3 | 6 | 6 | 6 | 0 | 0 | 0 | 1 | 0 | `radial_abslam_m16000` | 0.000e+00 | 0.458002 | 7.253e-03 | 2.299e+01 | -1.693e-02 | 0 | 2 |
| 0.3 | 7 | 6 | 7 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_pos_eps00533` | 0.000e+00 | 0.0848988 | -3.517e+00 | 1.331e+01 | 7.815e-02 | 75 | 0 |
| 0.3 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0500_k1_neg_eps00516` | 0.000e+00 | 0.152281 | -2.530e+00 | 1.190e+01 | 1.767e-01 | 150 | 0 |
| 0.3 | 9 | 6 | 9 | 1 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 0.000e+00 | 10.2679 | -4.037e+01 | 3.282e-01 | 1.149e+01 | 175 | 0 |
| 0.3 | 9 | 8 | 6 | 1 | 0 | 0 | 0 | 1 | `rhs_prolong_N06_cluster09` | 2.560e-04 | 10.268 | -4.013e+01 | -2.388e-02 | 1.150e+01 | 297 | 0 |
| 0.3 | 9 | 10 | 5 | 1 | 0 | 0 | 0 | 1 | `rhs_prolong_N08_cluster06` | 2.617e-04 | 10.268 | -4.002e+01 | -3.158e-03 | 1.150e+01 | 451 | 0 |
| 0.3 | 9 | 12 | 5 | 1 | 0 | 0 | 0 | 1 | `rhs_prolong_N10_cluster05` | 2.617e-04 | 10.268 | -4.002e+01 | -6.218e-03 | 1.151e+01 | 637 | 0 |
| 0.3 | 10 | 8 | 1 | 0 | 0 | 0 | 0 | 1 | `rhs_prolong_N06_cluster01` | 0.000e+00 | 0.158792 | -2.691e+00 | -3.505e-02 | 1.609e-01 | 297 | 0 |
| 0.3 | 11 | 8 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 0.000e+00 | 0.120919 | -2.194e+00 | 1.661e+01 | 1.053e-01 | 264 | 0 |
| 0.3 | 12 | 8 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 0.000e+00 | 0.170455 | -3.577e+00 | 1.847e+01 | 1.965e-01 | 264 | 0 |
| 0.3 | 13 | 10 | 1 | 0 | 0 | 0 | 0 | 1 | `rhs_prolong_N08_cluster01` | 0.000e+00 | 0.156765 | -2.502e+00 | -3.765e-02 | 1.562e-01 | 451 | 0 |
| 0.3 | 13 | 12 | 1 | 0 | 0 | 0 | 0 | 1 | `rhs_prolong_N10_cluster01` | 7.674e-04 | 0.156048 | -2.404e+00 | -3.918e-02 | 1.543e-01 | 637 | 0 |
| 0.3 | 14 | 10 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 0.000e+00 | 0.175877 | -4.785e+00 | 2.629e+01 | 2.018e-01 | 410 | 0 |
| 0.3 | 15 | 12 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 0.000e+00 | 0.177849 | -6.184e+00 | 3.545e+01 | 2.033e-01 | 588 | 0 |
| 0.5 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 1 | `highamp_convexeig_abslam_m16000_k1_neg_eps27531` | 0.000e+00 | 0.287823 | -5.687e+00 | -5.234e-02 | 3.078e-01 | 175 | 0 |
| 0.5 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00516` | 0.000e+00 | 0.258789 | -4.271e+00 | 2.011e+01 | 3.004e-01 | 150 | 0 |
| 0.5 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0150` | 0.000e+00 | 0.215072 | -2.660e+00 | 1.808e+01 | 2.346e-01 | 150 | 0 |
| 0.5 | 4 | 6 | 4 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m0500` | 0.000e+00 | 0.226036 | -3.475e+00 | 1.950e+00 | 1.884e-01 | 175 | 0 |
| 0.5 | 5 | 6 | 5 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0600` | 0.000e+00 | 0.142196 | -5.886e+00 | 2.228e+01 | 1.309e-01 | 75 | 0 |
| 0.5 | 6 | 6 | 6 | 1 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m10000` | 0.000e+00 | 6.02796 | -1.542e-01 | 2.341e+01 | -2.242e-01 | 0 | 0 |
| 0.5 | 6 | 8 | 4 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N06_cluster06` | 1.394e-04 | 6.028 | 4.976e-02 | 2.326e+01 | -1.403e-01 | 0 | 0 |
| 0.5 | 6 | 10 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N08_cluster04` | 1.423e-04 | 6.028 | 2.682e-02 | 2.320e+01 | -9.594e-02 | 0 | 1 |
| 0.5 | 6 | 12 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N10_cluster03` | 1.423e-04 | 6.028 | 2.847e-02 | 2.320e+01 | -6.970e-02 | 0 | 1 |
| 0.5 | 7 | 6 | 7 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m64000` | 0.000e+00 | 8.59679 | -7.902e+01 | 1.401e+02 | -4.748e-01 | 0 | 0 |
| 0.5 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `legacy_parab_neg_dense_a0120` | 0.000e+00 | 0.101328 | -5.863e+00 | 1.371e+01 | 9.122e-02 | 125 | 0 |
| 0.5 | 9 | 6 | 9 | 0 | 0 | 0 | 0 | 1 | `lowamp_convexeig_abslam_m0100_k1_neg_eps00172` | 0.000e+00 | 0.66599 | -3.160e+01 | -2.395e-02 | 8.603e-01 | 175 | 0 |
| 0.5 | 10 | 6 | 10 | 1 | 0 | 1 | 0 | 1 | `convexeig_abslam_m1050_k1_neg_eps01806` | 0.000e+00 | 0.264889 | -5.339e-01 | -4.886e-01 | 2.601e-01 | 175 | 0 |
| 0.5 | 10 | 8 | 2 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N06_cluster10` | 1.892e-08 | 0.264889 | -5.339e-01 | -4.886e-01 | 2.602e-01 | 297 | 0 |
| 0.5 | 10 | 10 | 2 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N08_cluster02` | 1.933e-08 | 0.264889 | -5.339e-01 | -4.885e-01 | 2.603e-01 | 451 | 0 |
| 0.5 | 10 | 12 | 2 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N10_cluster02` | 1.933e-08 | 0.264889 | -5.339e-01 | -4.885e-01 | 2.603e-01 | 637 | 0 |
| 0.5 | 11 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 0.000e+00 | 0.291049 | -6.055e+00 | 3.135e+01 | 3.357e-01 | 264 | 0 |
| 0.5 | 12 | 8 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster05` | 0.000e+00 | 0.204124 | -3.707e+00 | 2.794e+01 | 1.779e-01 | 264 | 0 |
| 0.5 | 13 | 8 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 0.000e+00 | 8.81966 | -1.869e+02 | 1.495e+02 | -2.143e-01 | 0 | 0 |
| 0.5 | 14 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster03` | 0.000e+00 | 0.300835 | -8.108e+00 | 4.467e+01 | 3.453e-01 | 410 | 0 |
| 0.5 | 15 | 10 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 0.000e+00 | 8.87544 | -2.131e+02 | 2.013e+02 | -1.975e-01 | 0 | 0 |
| 0.5 | 16 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 0.000e+00 | 0.304414 | -1.048e+01 | 6.026e+01 | 3.482e-01 | 588 | 0 |
| 0.5 | 17 | 12 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster04` | 0.000e+00 | 7.27118 | -3.120e+02 | 9.367e+02 | -9.015e-02 | 0 | 0 |
| 0.7 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 1 | `lowamp_radial_abslam_m0080` | 0.000e+00 | 0.859231 | -3.745e+01 | -6.223e-02 | 1.087e+00 | 175 | 0 |
| 0.7 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00722` | 0.000e+00 | 0.374144 | -6.109e+00 | 2.881e+01 | 4.345e-01 | 150 | 0 |
| 0.7 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0120` | 0.000e+00 | 0.308939 | -3.749e+00 | 2.574e+01 | 3.376e-01 | 150 | 0 |
| 0.7 | 4 | 6 | 4 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0450` | 0.000e+00 | 0.142654 | -8.233e+00 | 1.924e+01 | 1.285e-01 | 125 | 0 |
| 0.7 | 5 | 6 | 5 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0600` | 0.000e+00 | 0.20059 | -8.295e+00 | 3.140e+01 | 1.846e-01 | 75 | 0 |
| 0.7 | 6 | 6 | 6 | 1 | 1 | 0 | 1 | 0 | `radial_abslam_m1050` | 0.000e+00 | 0.385157 | 6.668e-01 | 8.019e-01 | -1.845e-02 | 0 | 1 |
| 0.7 | 6 | 8 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster06` | 1.085e-07 | 0.385157 | 6.669e-01 | 8.014e-01 | -1.160e-02 | 0 | 1 |
| 0.7 | 6 | 10 | 3 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster04` | 1.108e-07 | 0.385157 | 6.664e-01 | 8.015e-01 | -7.947e-03 | 0 | 1 |
| 0.7 | 6 | 12 | 2 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster03` | 1.108e-07 | 0.385157 | 6.664e-01 | 8.015e-01 | -5.781e-03 | 0 | 1 |
| 0.7 | 7 | 6 | 7 | 1 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 0.000e+00 | 4.15174 | -3.135e-02 | 1.580e+01 | -1.553e-01 | 0 | 0 |
| 0.7 | 7 | 8 | 5 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N06_cluster07` | 8.455e-05 | 4.15176 | 9.314e-02 | 1.568e+01 | -9.722e-02 | 0 | 0 |
| 0.7 | 7 | 10 | 4 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N08_cluster05` | 8.609e-05 | 4.15176 | 7.895e-02 | 1.565e+01 | -6.648e-02 | 0 | 1 |
| 0.7 | 7 | 12 | 3 | 1 | 0 | 0 | 1 | 0 | `rhs_prolong_N10_cluster04` | 8.608e-05 | 4.15176 | 8.001e-02 | 1.565e+01 | -4.830e-02 | 0 | 1 |
| 0.7 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 0.000e+00 | 5.35306 | -8.176e+01 | 2.310e+02 | -3.011e-01 | 0 | 0 |
| 0.7 | 9 | 6 | 9 | 0 | 0 | 0 | 0 | 0 | `highamp_radial_abslam_m40000` | 0.000e+00 | 5.99693 | -5.509e+01 | 9.751e+01 | -3.317e-01 | 0 | 0 |
| 0.7 | 10 | 6 | 10 | 0 | 0 | 0 | 0 | 1 | `lowamp_convexeig_abslam_m0200_k1_pos_eps01244` | 0.000e+00 | 0.428378 | -9.090e+00 | -7.924e-02 | 4.647e-01 | 175 | 0 |
| 0.7 | 11 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster02` | 0.000e+00 | 0.424527 | -8.709e+00 | 4.525e+01 | 4.901e-01 | 264 | 0 |
| 0.7 | 12 | 8 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster04` | 0.000e+00 | 0.769201 | -4.801e+01 | 1.185e+02 | 1.020e+00 | 231 | 0 |
| 0.7 | 13 | 8 | 3 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster05` | 0.000e+00 | 0.291617 | -5.304e+00 | 3.969e+01 | 2.542e-01 | 264 | 0 |
| 0.7 | 14 | 8 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 0.000e+00 | 5.64591 | -1.188e+02 | 2.625e+02 | -1.397e-01 | 0 | 0 |
| 0.7 | 15 | 8 | 7 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 0.000e+00 | 6.15776 | -1.300e+02 | 1.042e+02 | -1.501e-01 | 0 | 0 |
| 0.7 | 16 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 0.000e+00 | 0.440258 | -1.168e+01 | 6.464e+01 | 5.059e-01 | 410 | 0 |
| 0.7 | 17 | 10 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 0.000e+00 | 0.350382 | -9.484e+00 | 5.777e+01 | 3.343e-01 | 410 | 0 |
| 0.7 | 18 | 10 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 0.000e+00 | 5.90914 | -9.027e+01 | 3.470e+02 | -1.322e-01 | 0 | 0 |
| 0.7 | 19 | 10 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster07` | 0.000e+00 | 6.19813 | -1.472e+02 | 1.402e+02 | -1.382e-01 | 0 | 0 |
| 0.7 | 20 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 0.000e+00 | 0.446068 | -1.510e+01 | 8.728e+01 | 5.107e-01 | 588 | 0 |
| 0.7 | 21 | 12 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 0.000e+00 | 6.25031 | -1.629e+02 | 1.511e+02 | -8.321e-02 | 0 | 0 |
| 0.7 | 22 | 12 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 0.000e+00 | 5.02564 | -2.151e+02 | 6.459e+02 | -6.251e-02 | 0 | 0 |
| 0.85 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0300_k1_neg_eps00877` | 0.000e+00 | 0.470718 | -7.602e+00 | 3.589e+01 | 5.471e-01 | 150 | 0 |
| 0.85 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0100` | 0.000e+00 | 0.38554 | -4.586e+00 | 3.181e+01 | 4.222e-01 | 150 | 0 |
| 0.85 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0650` | 0.000e+00 | 0.245427 | -1.014e+01 | 3.839e+01 | 2.259e-01 | 75 | 0 |
| 0.85 | 4 | 6 | 4 | 1 | 0 | 1 | 0 | 1 | `lowamp_radial_abslam_m0550` | 0.000e+00 | 0.487907 | -1.051e+00 | -7.866e-01 | 4.850e-01 | 175 | 0 |
| 0.85 | 4 | 8 | 3 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N06_cluster04` | 3.070e-07 | 0.487907 | -1.050e+00 | -7.868e-01 | 4.852e-01 | 297 | 0 |
| 0.85 | 4 | 10 | 3 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N08_cluster03` | 3.135e-07 | 0.487907 | -1.050e+00 | -7.859e-01 | 4.853e-01 | 451 | 0 |
| 0.85 | 4 | 12 | 2 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N10_cluster03` | 3.135e-07 | 0.487907 | -1.050e+00 | -7.859e-01 | 4.853e-01 | 637 | 0 |
| 0.85 | 5 | 6 | 5 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m1050` | 0.000e+00 | 0.403481 | -3.494e+00 | 6.176e+00 | -2.549e-02 | 0 | 0 |
| 0.85 | 6 | 6 | 6 | 1 | 1 | 0 | 1 | 0 | `convexeig_abslam_m1050_k1_pos_eps07935` | 0.000e+00 | 3.28217 | 7.103e-02 | 1.221e+01 | -1.237e-01 | 0 | 28 |
| 0.85 | 6 | 8 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster06` | 5.790e-05 | 3.28219 | 1.566e-01 | 1.211e+01 | -7.744e-02 | 0 | 1 |
| 0.85 | 6 | 10 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster04` | 5.877e-05 | 3.28219 | 1.470e-01 | 1.209e+01 | -5.296e-02 | 0 | 1 |
| 0.85 | 6 | 12 | 3 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster04` | 5.876e-05 | 3.28219 | 1.478e-01 | 1.209e+01 | -3.847e-02 | 0 | 1 |
| 0.85 | 7 | 6 | 7 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m16_eig1_a4000` | 0.000e+00 | 4.81724 | -4.422e+01 | 7.812e+01 | -2.669e-01 | 0 | 0 |
| 0.85 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k1_pos_eps80000` | 0.000e+00 | 4.27324 | -6.518e+01 | 1.840e+02 | -2.407e-01 | 0 | 0 |
| 0.85 | 9 | 6 | 9 | 0 | 0 | 0 | 0 | 0 | `negdome_uref_c0700` | 0.000e+00 | 0.403481 | -6.176e+00 | 3.494e+00 | 3.370e-01 | 175 | 0 |
| 0.85 | 10 | 6 | 10 | 0 | 0 | 0 | 0 | 1 | `highamp_convexeig_abslam_m24000_k1_neg_eps70205` | 0.000e+00 | 0.56477 | -1.311e+01 | -1.059e-01 | 6.239e-01 | 175 | 0 |
| 0.85 | 11 | 6 | 11 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0100_k4_neg_eps00043` | 0.000e+00 | 0.347284 | -1.852e+01 | 4.554e+01 | 3.140e-01 | 175 | 0 |
| 0.85 | 12 | 6 | 12 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0100_k4_pos_eps00043` | 0.000e+00 | 0.347284 | -1.852e+01 | 4.554e+01 | 3.140e-01 | 175 | 0 |
| 0.85 | 13 | 6 | 13 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k2_neg_eps06612` | 0.000e+00 | 3.30525 | -8.228e+01 | 9.519e+01 | -1.173e-01 | 0 | 0 |
| 0.85 | 14 | 6 | 14 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k2_pos_eps06612` | 0.000e+00 | 3.30525 | -8.228e+01 | 9.519e+01 | -1.173e-01 | 0 | 0 |
| 0.85 | 15 | 6 | 15 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k3_neg_eps06620` | 0.000e+00 | 3.30525 | -6.193e+01 | 9.501e+01 | -1.165e-01 | 0 | 0 |
| 0.85 | 16 | 6 | 16 | 0 | 0 | 0 | 0 | 0 | `convexeig_abslam_m8000_k3_pos_eps06639` | 0.000e+00 | 3.30525 | -8.228e+01 | 9.519e+01 | -1.173e-01 | 0 | 0 |
| 0.85 | 17 | 6 | 17 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m12000_k3_pos_eps09958` | 0.000e+00 | 3.52027 | -2.345e+02 | 2.778e+02 | -1.316e-01 | 0 | 0 |
| 0.85 | 18 | 6 | 18 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_neg_eps26480` | 0.000e+00 | 4.69364 | -8.525e+02 | 3.593e+02 | -1.899e-01 | 0 | 0 |
| 0.85 | 19 | 6 | 19 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m32000_k3_pos_eps26556` | 0.000e+00 | 4.69364 | -7.370e+02 | 3.965e+02 | -1.864e-01 | 0 | 0 |
| 0.85 | 20 | 8 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster01` | 0.000e+00 | 0.540347 | -1.092e+01 | 5.696e+01 | 6.244e-01 | 264 | 0 |
| 0.85 | 21 | 8 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster03` | 0.000e+00 | 0.361622 | -6.587e+00 | 4.894e+01 | 3.154e-01 | 264 | 0 |
| 0.85 | 22 | 8 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster07` | 0.000e+00 | 4.95136 | -1.042e+02 | 8.368e+01 | -1.211e-01 | 0 | 0 |
| 0.85 | 23 | 8 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster08` | 0.000e+00 | 4.52219 | -9.479e+01 | 2.091e+02 | -1.123e-01 | 0 | 0 |
| 0.85 | 24 | 8 | 7 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster09` | 0.000e+00 | 0.398651 | -6.073e+00 | 5.977e+00 | 3.343e-01 | 297 | 0 |
| 0.85 | 25 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N06_cluster17` | 0.000e+00 | 3.51074 | -2.134e+02 | 2.703e+02 | -6.949e-02 | 0 | 0 |
| 0.85 | 26 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster01` | 0.000e+00 | 0.562881 | -1.467e+01 | 8.164e+01 | 6.475e-01 | 410 | 0 |
| 0.85 | 27 | 10 | 2 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster02` | 0.000e+00 | 0.337812 | -7.691e+00 | 7.234e+01 | 2.919e-01 | 410 | 0 |
| 0.85 | 28 | 10 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster05` | 0.000e+00 | 4.98512 | -1.171e+02 | 1.125e+02 | -1.113e-01 | 0 | 0 |
| 0.85 | 29 | 10 | 6 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N08_cluster06` | 0.000e+00 | 4.74589 | -7.218e+01 | 2.756e+02 | -1.064e-01 | 0 | 0 |
| 0.85 | 30 | 12 | 1 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster01` | 0.000e+00 | 0.571318 | -1.898e+01 | 1.104e+02 | 6.549e-01 | 588 | 0 |
| 0.85 | 31 | 12 | 4 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster05` | 0.000e+00 | 3.99306 | -1.703e+02 | 5.119e+02 | -4.986e-02 | 0 | 0 |
| 0.85 | 32 | 12 | 5 | 0 | 0 | 0 | 0 | 0 | `rhs_prolong_N10_cluster06` | 0.000e+00 | 5.01735 | -1.351e+02 | 1.210e+02 | -6.645e-02 | 0 | 0 |
| 1 | 1 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0120` | 0.000e+00 | 0.470508 | -5.452e+00 | 3.834e+01 | 5.166e-01 | 150 | 0 |
| 1 | 2 | 6 | 2 | 0 | 0 | 0 | 0 | 0 | `lowamp_convexeig_abslam_m0200_k1_neg_eps00688` | 0.000e+00 | 0.582213 | -9.264e+00 | 4.382e+01 | 6.774e-01 | 150 | 0 |
| 1 | 3 | 6 | 3 | 0 | 0 | 0 | 0 | 0 | `lowamp_radial_abslam_m0400` | 0.000e+00 | 0.291459 | -1.202e+01 | 4.554e+01 | 2.683e-01 | 75 | 0 |
| 1 | 4 | 6 | 4 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m0700` | 0.000e+00 | 0.490592 | -7.490e+00 | 4.258e+00 | 4.102e-01 | 175 | 0 |
| 1 | 5 | 6 | 5 | 0 | 0 | 0 | 0 | 0 | `radial_abslam_m1000` | 0.000e+00 | 0.490592 | -4.258e+00 | 7.490e+00 | -3.079e-02 | 0 | 0 |
| 1 | 6 | 6 | 6 | 1 | 1 | 0 | 1 | 0 | `radial_abslam_m2000` | 0.000e+00 | 2.62898 | 2.015e-01 | 9.468e+00 | -1.003e-01 | 0 | 24 |
| 1 | 6 | 8 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster06` | 3.790e-05 | 2.629 | 2.572e-01 | 9.380e+00 | -6.277e-02 | 0 | 1 |
| 1 | 6 | 10 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster04` | 3.827e-05 | 2.629 | 2.513e-01 | 9.370e+00 | -4.293e-02 | 0 | 1 |
| 1 | 6 | 12 | 4 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster04` | 3.826e-05 | 2.629 | 2.521e-01 | 9.370e+00 | -3.119e-02 | 0 | 1 |
| 1 | 7 | 6 | 7 | 0 | 0 | 0 | 0 | 0 | `highamp_convexeig_abslam_m24000_k1_pos_eps80000` | 0.000e+00 | 3.96249 | -3.633e+01 | 6.404e+01 | -2.200e-01 | 0 | 0 |
| 1 | 8 | 6 | 8 | 0 | 0 | 0 | 0 | 0 | `highamp_large_eig_blend_abslam_m12_eig1_a4000` | 0.000e+00 | 3.48207 | -5.300e+01 | 1.495e+02 | -1.967e-01 | 0 | 0 |
| 1 | 9 | 6 | 9 | 1 | 0 | 1 | 0 | 1 | `negdome_uref_c1000` | 0.000e+00 | 0.61022 | -1.378e+00 | -8.866e-01 | 6.118e-01 | 175 | 0 |
| 1 | 9 | 8 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N06_cluster09` | 7.628e-07 | 0.61022 | -1.375e+00 | -8.872e-01 | 6.121e-01 | 297 | 0 |
| 1 | 9 | 10 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N08_cluster07` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.854e-01 | 6.122e-01 | 451 | 0 |
| 1 | 9 | 12 | 7 | 1 | 0 | 1 | 0 | 1 | `rhs_prolong_N10_cluster07` | 7.786e-07 | 0.61022 | -1.375e+00 | -8.854e-01 | 6.122e-01 | 637 | 0 |
| 1 | 10 | 6 | 10 | 1 | 1 | 0 | 1 | 0 | `negtrack9_N12` | 0.000e+00 | 0.61022 | 8.866e-01 | 1.378e+00 | -2.831e-02 | 0 | 6 |
| 1 | 10 | 8 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N06_cluster10` | 7.628e-07 | 0.61022 | 8.872e-01 | 1.375e+00 | -1.778e-02 | 0 | 1 |
| 1 | 10 | 10 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N08_cluster08` | 7.786e-07 | 0.61022 | 8.854e-01 | 1.375e+00 | -1.218e-02 | 0 | 1 |
| 1 | 10 | 12 | 8 | 1 | 1 | 0 | 1 | 0 | `rhs_prolong_N10_cluster08` | 7.786e-07 | 0.61022 | 8.854e-01 | 1.375e+00 | -8.861e-03 | 0 | 1 |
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
