# SG state-dependent paper refresh

- Framework: isolated disk spectral-Galerkin weak moments `E'*W*R_grid`.
- Base examples: Examples 2--5 only; Example 1 was not rerun.
- Base level: `N=16`, `M=16`.
- Fold ladder: `N=[6,10,14,18,20]`, `M=[6,8,8,10,12]`.
- Merge candidates source: `D:\codex\.claude\worktrees\phase2-ma-disk\output\other_examples_fold_to_merge\20260516_151803\merge_candidates.csv`.

## ODE profile inputs

- Example 2 `u4`: `D:\codex\.claude\worktrees\phase2-ma-disk\output\diagnostic_radial_ode_u4_branches\20260502_170846`.
- Example 3 `one_plus_q2`: `D:\codex\.claude\worktrees\phase2-ma-disk\output\diagnostic_radial_ode_one_plus_neguq_sq_branches\20260502_164202`.
- Example 4 `one_plus_q3`: `D:\codex\.claude\worktrees\phase2-ma-disk\output\diagnostic_radial_ode_one_plus_neguq_sq_branches\20260502_165611`.
- Example 5 `exp_neg_u`: `D:\codex\.claude\worktrees\phase2-ma-disk\output\diagnostic_radial_ode_exp_neg_u_branches\20260502_170403`.

## Outputs

- `case_table.csv`: all SG cases.
- `base_summary.csv`: table-ready subcritical branch counts and extrema.
- `fold_summary.csv`: final-level SG diagnostics at the single-root candidates.
- `solutions.mat`: coefficient vectors used for solution-shape figures.

Base summary rows: `26`; fold summary rows: `4`.
