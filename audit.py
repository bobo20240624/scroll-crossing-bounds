"""Read-only checks of TIFXYZ cells. Row/column indices refer to the stored grid."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import tifffile
from proof import TICKS, check_diagonals, edge_bound
from scipy.spatial import cKDTree


def apply_mask(valid, mask):
    h, w = valid.shape
    if mask.ndim != 2 or mask.shape[0] % h or mask.shape[1] % w:
        raise ValueError("expect a 2-D mask with integer scale along each axis")
    return valid & (mask != 0).reshape(
        h, mask.shape[0] // h, w, mask.shape[1] // w
    ).all((1, 3))


def read_mesh(folder):
    files = ["x.tif", "y.tif", "z.tif", "meta.json"]
    for suffix in ("mask.png", "mask.tiff"):
        if (folder / suffix).exists():
            raise ValueError("only mask.tif supported, cannot ignore " + suffix)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    if meta.get("format") != "tifxyz":
        raise ValueError("expected tifxyz format")
    planes = [tifffile.imread(folder / f) for f in files[:3]]
    if any(x.ndim != 2 or x.dtype != np.float32 or min(x.shape) < 2 for x in planes):
        raise ValueError("expected 2-D float32 coordinate planes of size >= 2 x 2")
    coords = np.stack(planes, axis=-1)
    valid = np.all(np.isfinite(coords) & (coords >= 0), axis=-1)
    if (folder / "mask.tif").exists():
        files.append("mask.tif")
        valid = apply_mask(valid, tifffile.imread(folder / "mask.tif"))
    hashes = {f: hashlib.sha256((folder / f).read_bytes()).hexdigest() for f in files}
    return coords, valid, hashes


def cells(coords, valid):
    good = valid[1:, 1:] & valid[1:, :-1] & valid[:-1, 1:] & valid[:-1, :-1]
    r, c = np.where(good)
    corners = np.stack(
        (coords[r, c], coords[r, c + 1], coords[r + 1, c + 1], coords[r + 1, c]), axis=1
    )
    return r, c, corners


def candidates(rows, cols, corners):
    """Larger AABB queries for smaller neighbors. Every hit is checked again exactly."""
    if not len(corners):
        return
    lower = corners.min(axis=1).astype(np.float64)
    upper = corners.max(axis=1).astype(np.float64)
    centers = (lower + upper) * 0.5
    widths = (upper - lower).max(axis=1)
    tree = cKDTree(centers)
    # Inflate the broad phase slightly. No inflation in the proof stage.
    radius = widths + (1 + upper.max(axis=1)) * 1e-12
    for start in range(0, len(rows), 4096):
        sl = slice(start, start + 4096)
        nearby = tree.query_ball_point(centers[sl], radius[sl], p=np.inf)
        i = np.repeat(np.arange(len(nearby)) + start, list(map(len, nearby)))
        j = np.concatenate(nearby).astype(np.intp)
        keep = (widths[i] > widths[j]) | ((widths[i] == widths[j]) & (i < j))
        keep &= (abs(rows[i] - rows[j]) > 1) | (abs(cols[i] - cols[j]) > 1)
        keep &= ((lower[i] <= upper[j]) & (lower[j] <= upper[i])).all(axis=1)
        for a, b in zip(i[keep], j[keep]):
            yield (min(a, b), max(a, b))


def strongest(a, b):
    # One record per unordered pair even if several edges pierce a patch.
    best = None
    for side, (source, target) in enumerate(((a, b), (b, a))):
        for edge in range(4):
            p, q = source[edge], source[(edge + 1) % 4]
            if np.any(np.maximum(p, q) < target.min(axis=0)) or np.any(
                np.minimum(p, q) > target.max(axis=0)
            ):
                continue
            ticks = edge_bound(p, q, target)
            if ticks is None:
                continue
            if not check_diagonals(p, q, target):
                raise ArithmeticError("reference triangle test disagreed")
            if best is None or ticks > best[0]:
                best = ticks, side, edge
    return best


def audit(folder):
    xyz, valid, hashes = read_mesh(folder)
    rows, cols, corners = cells(xyz, valid)
    count, records = 0, []
    for i, j in candidates(rows, cols, corners):
        count += 1
        witness = strongest(corners[i], corners[j])
        if witness is None:
            continue
        ticks, side, edge = witness
        a, b = (j, i) if side else (i, j)
        records.append(
            {
                "source": [int(rows[a]), int(cols[a])],
                "edge": edge,
                "target": [int(rows[b]), int(cols[b])],
                "ticks": ticks,
            }
        )
    records.sort(key=lambda w: (-w["ticks"], w["source"], w["target"], w["edge"]))
    return {
        "schema": 1,
        "sha256": hashes,
        "grid": list(valid.shape),
        "cells": len(rows),
        "box_pairs": count,
        "ticks_per_voxel": TICKS,
        "pairs": len(records),
        "witnesses": records,
    }


def replay(folder, report):
    """Verify the positive records only, independent of the spatial search."""
    xyz, valid, hashes = read_mesh(folder)
    if (
        hashes != report["sha256"]
        or report["ticks_per_voxel"] != TICKS
        or report["schema"] != 1
    ):
        raise ValueError("input hash, units or schema mismatch")

    def cell(pos):
        r, c = pos
        if (
            type(r) is not int
            or type(c) is not int
            or not 0 <= r < len(valid) - 1
            or not 0 <= c < valid.shape[1] - 1
            or not valid[r : r + 2, c : c + 2].all()
        ):
            raise ValueError("bad cell")
        return xyz[[r, r, r + 1, r + 1], [c, c + 1, c + 1, c]]

    seen = set()
    for rec in report["witnesses"]:
        a, b = rec["source"], rec["target"]
        source, target = cell(a), cell(b)
        key = tuple(sorted((tuple(a), tuple(b))))
        k = rec["edge"]
        if (
            key in seen
            or max(abs(a[0] - b[0]), abs(a[1] - b[1])) < 2
            or type(k) is not int
            or not 0 <= k < 4
            or type(rec["ticks"]) is not int
        ):
            raise ValueError("duplicate pair, shared vertex or invalid record")
        seen.add(key)
        p, q = source[k], source[(k + 1) % 4]
        if edge_bound(p, q, target) != rec["ticks"] or not check_diagonals(
            p, q, target
        ):
            raise ValueError("witness failed")
    if len(seen) != report["pairs"]:
        raise ValueError("pair count mismatch")
    return len(seen)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mesh", type=Path)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="new JSON outside the input directory")
    group.add_argument("--verify", type=Path, help="replay the reported witnesses")
    args = p.parse_args()
    if args.verify:
        n = replay(args.mesh, json.loads(args.verify.read_text(encoding="utf-8")))
        print(f"Verified {n} listed pairs. Replay does not check completeness.")
    else:
        if args.out.resolve().is_relative_to(args.mesh.resolve()):
            p.error("write the report outside the mesh folder")
        report = audit(args.mesh)
        with args.out.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(report, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Certified {report['pairs']} pairs in {report['cells']} cells.")
        print("Counts are lower bounds. Zero does not establish a clean surface.")


if __name__ == "__main__":
    main()
