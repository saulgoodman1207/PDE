import csv
from pathlib import Path

import matplotlib.pyplot as plt

from branch_plot_templates import (
    draw_left_branch_template,
    draw_right_fold_template,
    setup_branch_style,
)


ROOT = Path(__file__).resolve().parents[2]
OUTDIR = Path(__file__).resolve().parent
SG_EX6_DIR = ROOT / "output" / "disk_sg_example6_paper_refresh" / "20260519_182603"
SUMMARY_CSV = SG_EX6_DIR / "summary_table.csv"
BASENAME = "example6_gradient_critical_branch_unified_N6_20"

LAMBDA_UPPER_NO_ODE_ROOT = 0.572759723663330


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def parse_depths(value):
    return [float(part) for part in value.split(";") if part.strip()]


def load_points():
    rows = [
        row
        for row in read_rows(SUMMARY_CSV)
        if int(float(row["N"])) == 20 and int(float(row["M"])) == 12
    ]
    branch_points = []
    merged = None
    for row in rows:
        lam = float(row["lambda"])
        count = int(float(row["accepted_convex_cluster_count"]))
        depths = sorted(parse_depths(row["u_min_values"]))
        if count >= 2 and len(depths) >= 2:
            branch_points.append((lam, depths[0], depths[-1]))
        elif count == 1 and depths:
            merged = (lam, depths[0])
    if merged is None:
        raise RuntimeError("No one-cluster SG candidate found in Example 6 summary.")
    branch_points = sorted(branch_points, key=lambda item: item[0])
    return branch_points, merged


def write_source_data(branch_points, merged):
    path = OUTDIR / f"{BASENAME}_source.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["lambda", "branch", "center_depth_a"])
        for lam, shallow, deep in branch_points:
            writer.writerow([lam, "shallow branch", shallow])
            writer.writerow([lam, "deep branch", deep])
        writer.writerow([merged[0], "SG one-cluster candidate", merged[1]])
        writer.writerow([LAMBDA_UPPER_NO_ODE_ROOT, "no ODE root upper bound", ""])


def main():
    setup_branch_style()
    branch_points, merged = load_points()
    write_source_data(branch_points, merged)

    last_two = branch_points[-1]
    lambda_lower = merged[0]

    fig, (ax0, ax1) = plt.subplots(
        1,
        2,
        figsize=(6.9, 2.55),
        gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.28},
        constrained_layout=False,
    )

    draw_left_branch_template(
        ax0,
        branch_points=branch_points,
        merged_point=merged,
        critical_span=(lambda_lower, LAMBDA_UPPER_NO_ODE_ROOT),
        title=r"$\det(D^2u)=\lambda^2\exp(-2u)(1+|\nabla u|^2)^2$",
        candidate_label="SG one-cluster candidate",
    )
    ax0.set_xlim(0.5620, 0.57290)
    ax0.set_ylim(0.515, 0.762)

    draw_right_fold_template(
        ax1,
        origin_lambda=last_two[0],
        merged_lambda=lambda_lower,
        upper_lambda=LAMBDA_UPPER_NO_ODE_ROOT,
        shallow_y=last_two[1],
        deep_y=last_two[2],
        merged_y=merged[1],
        scale=1.0e6,
        xlabel=r"$(\lambda-0.572756958)\times10^6$",
        terminal_label="no ODE root",
        candidate_label="SG one-cluster\ncandidate",
        right_title="near the fold",
        band_lo_lambda=lambda_lower,
        band_hi_lambda=LAMBDA_UPPER_NO_ODE_ROOT,
    )
    ax1.set_xlim(-0.20, 2.98)
    ax1.set_ylim(0.6303, 0.6359)
    ax1.set_yticks([0.631, 0.633, 0.635])

    fig.subplots_adjust(left=0.08, right=0.995, bottom=0.24, top=0.92)
    fig.savefig(OUTDIR / f"{BASENAME}.pdf", bbox_inches="tight")
    fig.savefig(OUTDIR / f"{BASENAME}.png", dpi=600, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
