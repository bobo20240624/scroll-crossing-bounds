"""Deduplicate neighboring pair hits, preserving both image-space locations."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path


def groups(witnesses):
    # Two unordered pairs are neighbors if both ends are within one grid
    # step in Chebyshev distance, allowing a swap of source and target.
    def key(a, b):
        return tuple(sorted((tuple(a), tuple(b))))

    remaining = {key(w["source"], w["target"]): w for w in witnesses}
    if len(remaining) != len(witnesses):
        raise ValueError("duplicate pair")
    result = []
    for first in sorted(remaining):
        if first not in remaining:
            continue
        region = []
        queue = [first]
        while queue:
            k = queue.pop()
            if k not in remaining:
                continue
            region.append(remaining.pop(k))
            (r, c), (s, d) = k
            for i, j, x, y in product((-1, 0, 1), repeat=4):
                candidate = key((r + i, c + j), (s + x, d + y))
                if candidate in remaining:
                    queue.append(candidate)
        result.append(
            sorted(
                region, key=lambda w: (-w["ticks"], w["source"], w["target"], w["edge"])
            )
        )
    return sorted(
        result, key=lambda g: (-g[0]["ticks"], -len(g), g[0]["source"], g[0]["target"])
    )


def rows(name, report):
    for i, group in enumerate(groups(report["witnesses"]), 1):
        best = group[0]
        r, c = best["source"]
        a, b = best["target"]
        yield {
            "mesh": name,
            "region": i,
            "pairs": len(group),
            "max_bound_voxels": best["ticks"] / report["ticks_per_voxel"],
            "source_row": r,
            "source_col": c,
            "edge": best["edge"],
            "target_row": a,
            "target_col": b,
        }


def write_review(reports, out):
    fields = [
        "mesh",
        "region",
        "pairs",
        "max_bound_voxels",
        "source_row",
        "source_col",
        "edge",
        "target_row",
        "target_col",
    ]
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    records = [row for name, d in reports.items() for row in rows(name, d)]
    writer.writerows(
        sorted(records, key=lambda r: (-r["max_bound_voxels"], r["mesh"], r["region"]))
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    import sys

    write_review(
        {args.report.stem: json.loads(args.report.read_text(encoding="utf8"))},
        sys.stdout,
    )
