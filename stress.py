"""Perturb real stored vertices at their reported bound, then check both splits."""

import argparse
import json
import random
from pathlib import Path

from audit import read_mesh
from proof import TICKS, check_diagonals


def stress(cache, reports):
    rng = random.Random(20261213)
    n = 0
    for name in sorted(json.loads((reports / "summary.json").read_text())):
        xyz, _, hashes = read_mesh(cache / name)
        report = json.loads((reports / (name + ".json")).read_text())
        if hashes != report["sha256"]:
            raise ValueError("hash mismatch")

        def cell(rc, xyz=xyz):
            r, c = rc
            return xyz[[r, r, r + 1, r + 1], [c, c + 1, c + 1, c]].tolist()

        for w in report["witnesses"]:
            source, target = cell(w["source"]), cell(w["target"])
            k = w["edge"]
            r = w["ticks"] / TICKS
            points = [source[k], source[(k + 1) % 4], *target]
            for _ in range(32):
                p, q, *quad = [
                    tuple(x + r * rng.choice((-1, 1)) for x in pt) for pt in points
                ]
                if not check_diagonals(p, q, quad):
                    raise ArithmeticError((name, w))
                n += 1
    print(f"{n} perturbed edge / patch cases passed both diagonal checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("reports", type=Path)
    args = parser.parse_args()
    stress(args.cache, args.reports)
