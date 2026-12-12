"""Reproduce a six-mesh comparison, optionally fetching pinned public data."""

import argparse
import hashlib
import json
import re
from pathlib import Path
from urllib.request import urlopen

from audit import audit, candidates, cells, read_mesh, replay
from proof import TICKS, triangle_hit
from review import groups, write_review

HERE = Path(__file__).resolve().parent
BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"


def materialize(cache, key, record, download):
    prefix = record["prefix"]
    if not re.fullmatch(
        r"PHerc[0-9A-Z]+/segments/[\w.-]+/mesh/[\w.-]+\.tifxyz/", prefix
    ):
        raise ValueError("unexpected prefix")
    root = cache / key
    if download:
        root.mkdir(exist_ok=True, parents=True)
    for f in ["meta.json", "x.tif", "y.tif", "z.tif"]:
        dest = root / f
        expected = record["sha256"][f]
        if not dest.exists() and download:
            with urlopen(BUCKET + prefix + f, timeout=45) as response:
                data = response.read(8 * 1024 * 1024 + 1)
            if (
                len(data) > 8 * 1024 * 1024
                or hashlib.sha256(data).hexdigest() != expected
            ):
                raise ValueError(f"unexpected object at {prefix}{f}")
            with dest.open("xb") as target:
                target.write(data)
        if hashlib.sha256(dest.read_bytes()).hexdigest() != expected:
            raise ValueError(f"unexpected local file {dest}")
    return root


def diagonal_controls(folder):
    # Independent segment-vs-triangle checks, sharing only the broad phase.
    xyz, valid, _ = read_mesh(folder)
    r, c, quads = cells(xyz, valid)
    either = both = 0
    for i, j in candidates(r, c, quads):
        crossed = [False, False]
        for a, b in ((quads[i], quads[j]), (quads[j], quads[i])):
            lo, hi = b.min(axis=0), b.max(axis=0)
            for k in range(4):
                p, q = a[k], a[(k + 1) % 4]
                if ((p < lo) & (q < lo)).any() or ((p > hi) & (q > hi)).any():
                    continue
                for d in range(2):
                    if not crossed[d]:
                        u, v, w, x = (b[(l + d) % 4] for l in range(4))
                        crossed[d] = triangle_hit(p, q, (u, v, w)) or triangle_hit(
                            p, q, (u, w, x)
                        )
        either += int(any(crossed))
        both += int(all(crossed))
    return either, both


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new directory")
    parser.add_argument(
        "--download",
        action="store_true",
        help="fetch missing pinned meshes from the public bucket",
    )
    args = parser.parse_args()
    manifest = json.loads((HERE / "samples.json").read_text(encoding="utf-8"))
    args.out.mkdir(parents=True, exist_ok=False)
    reports, summary = {}, {}
    for key, record in manifest.items():
        if not re.fullmatch(r"PHerc[0-9A-Z]+", key):
            raise ValueError("unexpected identifier")
        mesh = materialize(args.cache, key, record, args.download)
        report = audit(mesh)
        if report["sha256"] != record["sha256"]:
            raise ValueError("manifest mismatch")
        (args.out / (key + ".json")).write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        replay(mesh, report)
        either, both = diagonal_controls(mesh)
        regions = groups(report["witnesses"])
        summary[key] = {
            "cells": report["cells"],
            "box_pairs": report["box_pairs"],
            "either_split": either,
            "both_splits": both,
            "proved": report["pairs"],
            "regions": len(regions),
        }
        for denominator in (16, 8, 4, 2, 1):
            threshold = TICKS // denominator
            summary[key][f"pairs_at_1_over_{denominator}"] = sum(
                w["ticks"] >= threshold for w in report["witnesses"]
            )
            summary[key][f"regions_at_1_over_{denominator}"] = sum(
                reg[0]["ticks"] >= threshold for reg in regions
            )
        reports[key] = report
        print(
            key,
            report["cells"],
            either,
            both,
            report["pairs"],
            len(regions),
            flush=True,
        )
    (args.out / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    with (args.out / "regions.csv").open("w", encoding="utf-8", newline="") as f:
        write_review(reports, f)


if __name__ == "__main__":
    main()
