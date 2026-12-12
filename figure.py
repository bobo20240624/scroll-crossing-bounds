"""Optional publication figure. Run with one benchmark output directory."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from review import groups


def chart(folder, out):
    summary = json.loads((folder / "summary.json").read_text())
    example = json.loads((folder / "PHerc1667.json").read_text())

    def total(k):
        return sum(v[k] for v in summary.values())

    dark, dim, grid, accent, secondary = (
        "#142f42",
        "#526878",
        "#dfE7e9",
        "#b9401b",
        "#176c70",
    )
    mpl.rcParams.update(
        {
            "text.color": dark,
            "axes.labelcolor": dim,
            "xtick.color": dim,
            "ytick.color": dim,
            "font.family": "DejaVu Sans",
            "font.size": 10,
        }
    )
    fig = plt.figure(figsize=(12.8, 7.5), facecolor="#fcfcfa")
    fig.text(
        0.053,
        0.938,
        "VESUVIUS CHALLENGE    /    TIFXYZ  •  MESH QUALITY",
        fontsize=10,
        fontweight="bold",
        color=secondary,
    )
    fig.text(
        0.053,
        0.862,
        "Which crossings survive a small coordinate change?",
        fontsize=23,
        fontweight="bold",
    )
    fig.text(
        0.053,
        0.803,
        f"{len(summary)} sampled surfaces     /     {total('cells'):,} valid cells     /     {total('proved')} certified pairs     /     {total('regions')} review regions",
        fontsize=12,
        color=dim,
    )
    fig.text(
        0.053, 0.709, "Regions by guaranteed movement", fontsize=14, fontweight="bold"
    )
    fig.text(0.053, 0.667, "Across all samples, in voxels per coordinate", color=dim)
    ax = fig.add_axes([0.132, 0.264, 0.308, 0.366])
    labels = ["Stored", "1/16", "1/8", "1/4", "1/2", "1"]
    vals = [total("regions")] + [
        total("regions_at_1_over_" + str(x)) for x in (16, 8, 4, 2, 1)
    ]
    ax.barh(range(6), vals, height=0.54, color=[secondary] * 4 + [accent, dim])
    ax.set_yticks(range(6), labels)
    ax.set_xticks([])
    ax.set_ylim(5.5, -0.5)
    ax.set_xlim(0, 78)
    ax.set_frame_on(False)
    ax.tick_params(length=0, pad=9)
    for i, n in enumerate(vals):
        ax.text(
            n + 1.4,
            i,
            str(n),
            va="center",
            fontweight="bold",
            fontsize=12,
            color=accent if i == 4 else dark,
        )
    fig.text(0.053, 0.191, "Each row counts regions with at least one pair", color=dim)
    fig.text(0.053, 0.158, "certified at that movement or greater.", color=dim)
    fig.text(0.536, 0.709, "PHerc1667   /   w041", fontsize=14, fontweight="bold")
    fig.text(0.536, 0.667, "One location per region on the stored grid", color=dim)
    a = fig.add_axes([0.548, 0.196, 0.377, 0.424])
    a.set_facecolor("#f1f5f4")
    height, width = example["grid"]
    a.set_xlim(0, width)
    a.set_ylim(height, 0)
    a.set_xticks(np.arange(0, width, 100))
    a.set_yticks(np.arange(0, height, 100))
    a.grid(True, color=grid, zorder=0)
    a.tick_params(length=0, labelsize=9)
    for spine in a.spines.values():
        spine.set_visible(False)
    a.set_xlabel("column")
    a.set_ylabel("row")
    for region in reversed(groups(example["witnesses"])):
        row, col = region[0]["source"]
        strong = region[0]["ticks"] * 2 >= example["ticks_per_voxel"]
        a.scatter(
            col,
            row,
            c=accent if strong else secondary,
            s=40 if strong else 22,
            edgecolors="white",
            linewidth=0.6,
            zorder=4 if strong else 3,
        )
    top = example["witnesses"][0]
    label = f"Top bound   {top['ticks'] / example['ticks_per_voxel']:.3f}"
    a.annotate(
        label,
        xy=tuple(reversed(top["source"])),
        xytext=(22, 92),
        fontsize=10,
        fontweight="bold",
        color=dark,
        arrowprops={"arrowstyle": "->", "color": dark},
        zorder=5,
    )
    fig.text(
        0.053,
        0.065,
        "Orange marks regions reaching half a voxel. Bounds apply to the stored mesh geometry. They do not establish a physical defect in the papyrus.",
        fontsize=9.3,
        color=dim,
    )
    with out.open("xb") as f:
        fig.savefig(f, format="png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    chart(args.reports, args.output)
