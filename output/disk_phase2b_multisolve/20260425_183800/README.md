# Disk Phase 2b production run

This is the formal Phase 2b multi-solve run after adding the amplitude-preserved
`parab_neg_a050` anchor to `disk_anchor_gallery`.

## Configuration

- N: 20
- M: 20
- lambda_grid: [0.1, 0.3, 1, 3, 6, 10, 14, 20]
- lambda_star: 1
- lambda_star_source: override
- anchor gallery: flat, parab_neg, parab_neg_a050, parab_pos, eig1_neg, eig3_neg
- output_dir: output/disk_phase2b_multisolve/20260425_183800

## Accepted convex clusters

- cluster 2: members `parab_neg`, `eig1_neg`; min_hessian_eig 0.207614815345479; l2_norm 3.08125091947229
- cluster 3: member `parab_neg_a050`; min_hessian_eig 0.990969410263513; l2_norm 0.517634287551595

The L2 distance between the two accepted representatives is
2.566184385139643, well above the 1e-3 distinct-branch threshold.

## Files

- `summary.md`: run metadata, lambda sweep, per-anchor results, cluster table
- `history.csv`: per-anchor homotopy history
- `lambda_sweep.png`: lambda-sweep diagnostic plot
- `branch_2.png`, `branch_3.png`: accepted branch surface renderings
