# Disk Phase 2b summary

## Run metadata

- N: 20
- M: 20
- lambda_star: 1
- lambda_star_source: override
- newton_tol: 1e-10
- max_homotopy_steps: 20
- total_cpu_seconds: 30.3581016
- git_hash: f8e98866
- git_status: dirty
- git_provenance_note: generated before the Task 11 completion commit while the
  demo path-bootstrap, completion README, and artifact files were still
  uncommitted; the enclosing commit records those final changes.

## Lambda sweep table

| lambda | success | final_residual | l2_norm | min_hessian_eig | max_hessian_eig | indef_ratio | newton_iters | cpu_seconds | lambda_star |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1 | false | 1.45110682018926e-16 | 2.03998103303916 | 0.057813904166697 | 5.17839844172308 | 0 | 29 | 1.574711 | false |
| 0.3 | true | 2.56912546792165e-15 | 0.0822131098267799 | -8.87764776820192 | 19.5692435160154 | 0.476190476190476 | 116 | 1.4521909 | false |
| 1 | true | 1.38849494781675e-14 | 3.08125091947229 | 0.207614815345479 | 11.9090070623878 | 0 | 92 | 1.1337409 | false |
| 3 | false | 3.94486076109867e-11 | 0.523749381694121 | -6.10430400166889 | 12.3385235336381 | 0.285714285714286 | 50 | 6.4497589 | false |
| 6 | true | 2.78110867668602e-14 | 0.655499278003824 | -159.167335219038 | 75.2253625864381 | 0.476190476190476 | 125 | 4.1140154 | false |
| 10 | true | 1.264782549526e-13 | 0.300964143626296 | -86.4765363949558 | 174.769662153495 | 0.0952380952380952 | 111 | 2.7608754 | false |
| 14 | false | 8.30759072645293e-14 | 1.0752856123361 | -211.055790044595 | 742.060444459625 | 0.523809523809524 | 68 | 5.3577314 | false |
| 20 | true | 2.55351295663786e-13 | 0.82546479540472 | -266.421212889639 | 175.253771531641 | 0.523809523809524 | 87 | 1.3378615 | false |

## Per-anchor results at lambda*

| anchor_label | success | final_residual | l2_norm | min_hessian_eig | symmetry | cluster_id | failure_reason |
| --- | --- | --- | --- | --- | --- | --- | --- |
| flat | true | 1.31470355435592e-15 | 0.535785223048144 | -35.4145434632892 | radial | 1 |  |
| parab_neg | true | 1.38849494781675e-14 | 3.08125091947229 | 0.207614815345479 | radial | 2 |  |
| parab_pos | true | 6.36722200719547e-17 | 0.517634287551595 | -1.03262303514759 | radial | 3 |  |
| eig1_neg | true | 3.03086932814637e-14 | 3.08125091947229 | 0.20761481534548 | radial | 2 |  |
| eig3_neg | true | 1.58926691251615e-14 | 0.112257210114443 | -71.4126906617184 | radial | 4 |  |

## Clusters

| cluster_id | member_anchors | l2_norm_rep | min_hessian_eig_rep | symmetry | accepted |
| --- | --- | --- | --- | --- | --- |
| 1 | flat | 0.535785223048144 | -35.4145434632892 | radial | false |
| 2 | parab_neg, eig1_neg | 3.08125091947229 | 0.207614815345479 | radial | true |
| 3 | parab_pos | 0.517634287551595 | -1.03262303514759 | radial | false |
| 4 | eig3_neg | 0.112257210114443 | -71.4126906617184 | radial | false |

## Conclusion

Phase 2b acceptance: 1 accepted convex branches at lambda* = 1.
