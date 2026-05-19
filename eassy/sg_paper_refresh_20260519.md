# SG paper refresh, 2026-05-19

This note records the numerical data and plotting provenance for the SG refresh
of the example section in `lx20240201_revise.tex`.

## Manuscript files

- TeX source: `eassy/lx20240201_revise.tex`
- Compiled PDF: `eassy/lx20240201_revise.pdf`

## Algorithm code

- SG framework: `tmp/disk_spectral_galerkin_compare/`
- State-dependent examples driver:
  `tmp/disk_spectral_galerkin_compare/run_sg_state_examples_for_paper.m`
- Gradient-dependent Example 6 driver:
  `tmp/disk_spectral_galerkin_compare/run_sg_example6_prolong_ladder.m`

## Output mapping

- Example 1: not rerun in this refresh. The manuscript keeps the previous
  figure/data paths for the manufactured non-radial validation.
- Example 2, `det(D^2u)=lambda(1+u^4)`:
  `output/disk_sg_state_examples_for_paper/20260519_182537/`
  with rows `paper_example=2` in `base_summary.csv` and `fold_summary.csv`.
- Example 3, `det(D^2u)=lambda^2(1+(-u)^2)^2`:
  `output/disk_sg_state_examples_for_paper/20260519_182537/`
  with rows `paper_example=3` in `base_summary.csv` and `fold_summary.csv`.
- Example 4, `det(D^2u)=lambda^2(1+(-u)^3)^2`:
  `output/disk_sg_state_examples_for_paper/20260519_182537/`
  with rows `paper_example=4` in `base_summary.csv` and `fold_summary.csv`.
- Example 5, `det(D^2u)=lambda exp(-u)`:
  `output/disk_sg_state_examples_for_paper/20260519_182537/`
  with rows `paper_example=5` in `base_summary.csv` and `fold_summary.csv`;
  the two-solution shape figure uses coefficients stored in `solutions.mat`.
- Example 6,
  `det(D^2u)=lambda^2 exp(-2u)(1+|grad u|^2)^2`:
  `output/disk_sg_example6_paper_refresh/20260519_182603/`
  with branch-count rows in `summary_table.csv` and per-seed rows in
  `case_table.csv`.

## Plotting provenance

The figures were regenerated from the existing plotting style/template rather
than redesigned visually.

- Branch coalescence figures for Examples 2--5:
  `eassy/figures/make_branch_coalescence_per_example.py`
- Gradient-dependent branch figure for Example 6:
  `eassy/figures/make_example6_gradient_critical_branch_sg.py`
- Example 5 two-solution shape figure:
  `eassy/figures/make_sg_solution_shape_figures.m`
- Shared plotting template:
  `eassy/figures/branch_plot_templates.py`

## Verification commands

- `runtests('tmp/disk_spectral_galerkin_compare/tests/test_sg_disk_framework.m')`
  reported 11 passed tests.
- `latexmk -xelatex -interaction=nonstopmode -halt-on-error lx20240201_revise.tex`
  completed with exit code 0 in `eassy/`.
