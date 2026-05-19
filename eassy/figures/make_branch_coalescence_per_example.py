import csv
from collections import OrderedDict
from pathlib import Path

import matplotlib.pyplot as plt

from branch_plot_templates import (
    draw_left_branch_template,
    draw_right_fold_template,
    setup_branch_style,
)


ROOT = Path(__file__).resolve().parents[2]
OUTDIR = Path(__file__).resolve().parent

SG_STATE_DIR = ROOT / "output" / "disk_sg_state_examples_for_paper" / "20260519_182537"
SG_BASE_CSV = SG_STATE_DIR / "base_summary.csv"
SG_FOLD_CSV = SG_STATE_DIR / "fold_summary.csv"
MERGE_CSV = ROOT / "output" / "other_examples_fold_to_merge" / "20260516_151803" / "merge_candidates.csv"
REFINE_CSV = ROOT / "output" / "other_examples_fold_refine_unified_nm" / "20260516_132105" / "ode_refine_scan.csv"
DEEP_CSV = ROOT / "output" / "other_examples_fold_to_merge" / "20260516_151803" / "ode_deep_bisection.csv"


EXAMPLES = [
    {
        "key": "u4",
        "example": 2,
        "title": r"$\det(D^2u)=\lambda(1+u^4)$",
        "filename": "example2_u4_branch_coalescence",
    },
    {
        "key": "one_plus_q2",
        "example": 3,
        "title": r"$\det(D^2u)=\lambda^2(1+(-u)^2)^2$",
        "filename": "example3_q2_branch_coalescence",
    },
    {
        "key": "one_plus_q3",
        "example": 4,
        "title": r"$\det(D^2u)=\lambda^2(1+(-u)^3)^2$",
        "filename": "example4_q3_branch_coalescence",
    },
    {
        "key": "exp_neg_u",
        "example": 5,
        "title": r"$\det(D^2u)=\lambda\exp(-u)$",
        "filename": "example5_exp_neg_u_branch_coalescence",
    },
]


def setup_style():
    setup_branch_style()


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def as_float(value):
    if value is None or value == "" or value == "NaN":
        return None
    return float(value)


def load_merge():
    rows = read_rows(MERGE_CSV)
    return {row["equation"]: row for row in rows}


def load_sg_base():
    rows = read_rows(SG_BASE_CSV)
    by_key = {example["key"]: [] for example in EXAMPLES}
    for row in rows:
        key = row["equation"]
        if key not in by_key:
            continue
        by_key[key].append(
            (
                float(row["lambda"]),
                -float(row["shallow_u_min"]),
                -float(row["deep_u_min"]),
            )
        )
    return {key: unique_sorted(points) for key, points in by_key.items()}


def load_sg_fold():
    rows = read_rows(SG_FOLD_CSV)
    return {row["equation"]: row for row in rows}


def two_root_points(rows, key):
    points = []
    for row in rows:
        if row["equation"] != key:
            continue
        if int(float(row["unique_root_count"])) < 2:
            continue
        lam = as_float(row["lambda"])
        a1 = as_float(row["a1"])
        a2 = as_float(row["a2"])
        if lam is None or a1 is None or a2 is None:
            continue
        points.append((lam, a1, a2))
    return points


def unique_sorted(points):
    by_lam = OrderedDict()
    for lam, a1, a2 in sorted(points, key=lambda item: item[0]):
        by_lam[round(lam, 14)] = (lam, a1, a2)
    return list(by_lam.values())


def collect_global_points(example, base_points, refine_rows, deep_rows, merge_row):
    points = list(base_points[example["key"]])
    points += two_root_points(refine_rows, example["key"])
    points += two_root_points(deep_rows, example["key"])
    points.append(
        (
            float(merge_row["lambda_two_low"]),
            float(merge_row["a1"]),
            float(merge_row["a2"]),
        )
    )
    return unique_sorted(points)


def collect_zoom_points(key, deep_rows, merge_row, fold_row):
    lam_two = float(merge_row["lambda_two_low"])
    lam_c = float(fold_row["lambda"])
    width = max(abs(lam_c - lam_two), 1e-16)
    window = 8.5 * width
    points = []
    singles = []
    for row in deep_rows:
        if row["equation"] != key:
            continue
        lam = as_float(row["lambda"])
        if lam is None or abs(lam - lam_two) > window:
            continue
        a1 = as_float(row["a1"])
        a2 = as_float(row["a2"])
        count = int(float(row["unique_root_count"]))
        if count >= 2 and a1 is not None and a2 is not None:
            points.append((lam, a1, a2))
        elif count == 1 and a1 is not None:
            singles.append((lam, a1))
    points.append((lam_two, float(merge_row["a1"]), float(merge_row["a2"])))
    candidate = (lam_c, float(fold_row["center_depth"]))
    return unique_sorted(points), sorted(singles, key=lambda item: item[0]), candidate, lam_two, width


def local_axis_spec(origin_lambda, width):
    if width < 1e-10:
        scale = 1e10
        exponent = 10
        decimals = 13
    else:
        scale = 1e8
        exponent = 8
        decimals = 11
    base = f"{origin_lambda:.{decimals}f}".rstrip("0").rstrip(".")
    label = rf"$(\lambda-{base})\times10^{{{exponent}}}$"
    return scale, label


def choose_right_panel_origin(points, lam_two, width, target_widths=25.0):
    if width <= 0:
        return points[-1]
    candidates = [point for point in points if point[0] < lam_two]
    if not candidates:
        return points[-1]
    return min(candidates, key=lambda point: abs((lam_two - point[0]) / width - target_widths))


def choose_right_panel_upper(single_points, lam_c, width):
    candidates = [point for point in single_points if point[0] > lam_c]
    if candidates:
        return candidates[0][0]
    return lam_c + width


def write_source_data(example, global_points, zoom_points, single_points, candidate):
    path = OUTDIR / f"{example['filename']}_source.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["panel", "lambda", "branch", "center_depth_a"])
        for lam, shallow, deep in global_points:
            writer.writerow(["global", lam, "shallow branch", shallow])
            writer.writerow(["global", lam, "deep branch", deep])
        for lam, shallow, deep in zoom_points:
            writer.writerow(["zoom", lam, "shallow branch", shallow])
            writer.writerow(["zoom", lam, "deep branch", deep])
        for lam, value in single_points:
            writer.writerow(["zoom", lam, "single ODE root", value])
        writer.writerow(["candidate", candidate[0], "SG one-cluster candidate", candidate[1]])


def plot_example(example, base_points, refine_rows, deep_rows, merge_rows, fold_rows):
    key = example["key"]
    merge_row = merge_rows[key]
    fold_row = fold_rows[key]
    global_points = collect_global_points(example, base_points, refine_rows, deep_rows, merge_row)
    zoom_points, single_points, candidate, lam_two, width = collect_zoom_points(
        key, deep_rows, merge_row, fold_row
    )
    write_source_data(example, global_points, zoom_points, single_points, candidate)

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(6.7, 2.35),
        gridspec_kw={"width_ratios": [1.58, 1.0], "wspace": 0.28},
    )

    lam_c, a_c = candidate

    draw_left_branch_template(
        ax1,
        branch_points=global_points,
        merged_point=(lam_c, a_c),
        critical_span=(lam_two, lam_c),
        title=example["title"],
    )

    origin_lambda, origin_shallow, origin_deep = choose_right_panel_origin(global_points, lam_two, width)
    upper_lambda = choose_right_panel_upper(single_points, lam_c, width)
    scale, local_label = local_axis_spec(origin_lambda, width)
    draw_right_fold_template(
        ax2,
        origin_lambda=origin_lambda,
        merged_lambda=lam_c,
        upper_lambda=upper_lambda,
        shallow_y=origin_shallow,
        deep_y=origin_deep,
        merged_y=a_c,
        scale=scale,
        xlabel=local_label,
        terminal_label="one ODE root",
        candidate_label="SG one-cluster\ncandidate",
        right_title="terminal window",
        band_lo_lambda=lam_two,
        band_hi_lambda=upper_lambda,
    )

    fig.savefig(OUTDIR / f"{example['filename']}.pdf", bbox_inches="tight")
    fig.savefig(OUTDIR / f"{example['filename']}.png", dpi=600, bbox_inches="tight")
    plt.close(fig)


def main():
    setup_style()
    merge_rows = load_merge()
    base_points = load_sg_base()
    fold_rows = load_sg_fold()
    refine_rows = read_rows(REFINE_CSV)
    deep_rows = read_rows(DEEP_CSV)
    for example in EXAMPLES:
        plot_example(example, base_points, refine_rows, deep_rows, merge_rows, fold_rows)


if __name__ == "__main__":
    main()
