import math

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.ticker import FormatStrFormatter, MaxNLocator


BLUE = "#2b6cb0"
ORANGE = "#b7682b"
BLACK = "#303030"
GRAY = "#d8d8d8"


def label_fontproperties(label, size):
    if any(ord(ch) > 127 for ch in label):
        font_path = font_manager.findfont("Microsoft YaHei", fallback_to_default=False)
        return font_manager.FontProperties(fname=font_path, size=size)
    return font_manager.FontProperties(size=size)


def setup_branch_style():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.size": 7.0,
            "axes.labelsize": 7.2,
            "axes.titlesize": 7.3,
            "xtick.labelsize": 6.3,
            "ytick.labelsize": 6.3,
            "legend.fontsize": 6.3,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "xtick.major.size": 2.8,
            "ytick.major.size": 2.8,
            "axes.unicode_minus": False,
        }
    )


def clean_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#e9e9e9", lw=0.5)
    ax.tick_params(direction="out", pad=2)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)


def draw_left_branch_template(
    ax,
    branch_points,
    merged_point,
    critical_span,
    title,
    ylabel=r"center depth $a$",
    candidate_label="single-root candidate",
):
    lam = [p[0] for p in branch_points]
    shallow = [p[1] for p in branch_points]
    deep = [p[2] for p in branch_points]
    lam_c, a_c = merged_point
    span_lo, span_hi = critical_span

    ax.plot(
        lam,
        deep,
        color=ORANGE,
        lw=1.25,
        marker="s",
        ms=2.7,
        mfc="white",
        mec=ORANGE,
        mew=0.8,
        label="deep branch",
    )
    ax.plot(
        lam,
        shallow,
        color=BLUE,
        lw=1.25,
        marker="o",
        ms=2.7,
        mfc="white",
        mec=BLUE,
        mew=0.8,
        label="shallow branch",
    )
    ax.scatter([lam_c], [a_c], s=18, color=BLACK, zorder=4, label=candidate_label)
    ax.axvspan(span_lo, span_hi, color="#d9d9d9", alpha=0.65, lw=0)
    ax.set_title(title, pad=3)
    ax.set_xlabel(r"$\lambda$")
    ax.set_ylabel(ylabel)
    clean_axis(ax)
    ax.legend(frameon=False, loc="best", handlelength=1.6)


def draw_right_fold_template(
    ax,
    origin_lambda,
    merged_lambda,
    upper_lambda,
    shallow_y,
    deep_y,
    merged_y,
    scale,
    xlabel,
    terminal_label,
    candidate_label="terminal\ncandidate",
    right_title="near the fold",
    band_lo_lambda=None,
    band_hi_lambda=None,
):
    x0 = (origin_lambda - origin_lambda) * scale
    xm = (merged_lambda - origin_lambda) * scale
    xu = (upper_lambda - origin_lambda) * scale
    if band_lo_lambda is None:
        band_lo_lambda = merged_lambda
    if band_hi_lambda is None:
        band_hi_lambda = upper_lambda
    xb0 = (band_lo_lambda - origin_lambda) * scale
    xb1 = (band_hi_lambda - origin_lambda) * scale

    ax.plot([x0, xm], [shallow_y, merged_y], color=BLUE, lw=1.25, ls=(0, (3, 2)), zorder=2)
    ax.plot([x0, xm], [deep_y, merged_y], color=ORANGE, lw=1.25, ls=(0, (3, 2)), zorder=2)
    ax.scatter([x0], [shallow_y], marker="o", s=28, facecolors="white",
               edgecolors=BLUE, linewidths=1.05, zorder=4)
    ax.scatter([x0], [deep_y], marker="s", s=28, facecolors="white",
               edgecolors=ORANGE, linewidths=1.05, zorder=4)
    ax.scatter([xm], [merged_y], s=24, color="#2f2f2f", zorder=5)
    ax.axvspan(min(xb0, xb1), max(xb0, xb1), color=GRAY, alpha=0.9, lw=0, zorder=0)
    ax.axvline(xu, color="#6f6f6f", lw=0.75, ls=(0, (1.2, 1.6)), zorder=1)
    clean_axis(ax)

    xmax = max(xm, xu, xb0, xb1)
    xpad_left = max(0.05 * xmax, 0.12)
    xpad_right = max(0.025 * xmax, 0.05)
    ax.set_xlim(-xpad_left, xmax + xpad_right)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))

    y_values = [shallow_y, deep_y, merged_y]
    y_min = min(y_values)
    y_max = max(y_values)
    pad = max((y_max - y_min) * 0.26, 0.0015)
    ax.set_ylim(y_min - pad, y_max + pad)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))

    ax.set_xlabel(xlabel)
    ax.set_title(right_title, pad=2)
    ax.annotate(
        candidate_label,
        xy=(xm, merged_y),
        xytext=(0.49, 0.20),
        textcoords="axes fraction",
        ha="left",
        va="center",
        fontsize=6.7,
        color="#333333",
        arrowprops=dict(arrowstyle="-", lw=0.55, color="#333333", shrinkA=1, shrinkB=2),
    )
    ax.annotate(
        terminal_label,
        xy=(xu, y_max + 0.35 * pad),
        xytext=(0.70, 0.90),
        textcoords="axes fraction",
        ha="right",
        va="center",
        fontproperties=label_fontproperties(terminal_label, 6.7),
        color="#555555",
        arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555", shrinkA=1, shrinkB=1),
    )
    ax.text(
        0.50,
        0.04,
        "critical interval",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=6.4,
        color="#555555",
    )
