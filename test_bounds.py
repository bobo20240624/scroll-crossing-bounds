import copy
import random
import tempfile
import unittest
from itertools import combinations
from pathlib import Path

import numpy as np
import tifffile
from audit import apply_mask, audit, candidates, cells, read_mesh, replay
from proof import TICKS, check_diagonals, edge_bound
from review import groups

SQUARE = [(0, 0, 0), (8, 0, 0), (8, 8, 0), (0, 8, 0)]
P, Q = (4, 4, -5), (4, 4, 5)


class Geometry(unittest.TestCase):
    def test_invariance(self):
        t = edge_bound(P, Q, SQUARE)
        self.assertGreater(t, 0)
        # The projected hit lies exactly on both diagonals.
        self.assertTrue(check_diagonals(P, Q, SQUARE))
        self.assertEqual(edge_bound(P, Q, SQUARE[::-1]), t)
        shift = lambda p: tuple(x + 4096 for x in p)
        self.assertEqual(edge_bound(shift(P), shift(Q), list(map(shift, SQUARE))), t)
        self.assertIsNotNone(edge_bound(Q, P, SQUARE))

    def test_endpoint_and_boundary(self):
        for a, b in [
            ((0, 2, -5), (0, 2, 5)),
            ((4, 4, 0), Q),
            ((4, 4, 1), Q),
            ((-2, 0, 0), (9, 0, 0)),
            (P, P),
        ]:
            self.assertIsNone(edge_bound(a, b, SQUARE))
        self.assertIsNone(edge_bound(P, Q, [SQUARE[0]] * 4))

    def test_strict_at_small_scale(self):
        shrink = lambda p: tuple(x * 2.0 ** (-25) for x in p)
        self.assertEqual(edge_bound(shrink(P), shrink(Q), list(map(shrink, SQUARE))), 0)

    def test_box_stress(self):
        rng = random.Random(7349)
        quad = [(0, 0, 0), (8, 0, 1), (8, 8, -1), (0, 8, 0)]
        r = edge_bound(P, Q, quad) / TICKS
        self.assertGreater(r, 0)
        for _ in range(300):
            p, q, *corners = [
                tuple(a + r * rng.choice([-1, 1]) for a in pt) for pt in (P, Q, *quad)
            ]
            self.assertTrue(check_diagonals(p, q, corners))

    def test_candidate_recall_against_all_pairs(self):
        rng = np.random.default_rng(320)
        for n in range(2, 10):
            x = rng.integers(0, 15, (n, n, 3)).astype(np.float32)
            r, c, v = cells(x, rng.uniform(size=(n, n)) > 0.1)
            lo, hi = v.min(axis=1), v.max(axis=1)
            truth = {
                (i, j)
                for i, j in combinations(range(len(r)), 2)
                if max(abs(r[i] - r[j]), abs(c[i] - c[j])) > 1
                and (lo[i] <= hi[j]).all()
                and (lo[j] <= hi[i]).all()
            }
            got = list(candidates(r, c, v))
            self.assertEqual(len(got), len(set(got)))
            self.assertEqual(set(got), truth)


class Files(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        x = np.full((2, 5, 3), -1, dtype=np.float32)
        x[0, 0], x[0, 1], x[1, 1], x[1, 0] = P, Q, (9, 4, 5), (9, 4, -5)
        x[0, 3], x[0, 4], x[1, 4], x[1, 3] = SQUARE
        for k, name in enumerate("xyz"):
            plane = x[:, :, k].copy()
            if k == 2:
                plane[:, [0, 1, 3, 4]] += 12
            tifffile.imwrite(self.folder / (name + ".tif"), plane)
        (self.folder / "meta.json").write_text('{"format":"tifxyz"}', encoding="utf8")

    def test_replay_and_reject_changes(self):
        result = audit(self.folder)
        self.assertEqual(result["pairs"], 1)
        self.assertEqual(replay(self.folder, result), 1)
        for key, value in [("ticks", 100000), ("target", [-1, 1]), ("edge", 5)]:
            bad = copy.deepcopy(result)
            bad["witnesses"][0][key] = value
            with self.assertRaises(ValueError):
                replay(self.folder, bad)
        tifffile.imwrite(self.folder / "mask.tif", np.ones((2, 5), dtype=np.uint8))
        with self.assertRaises(ValueError):
            replay(self.folder, result)

    def test_invalidated_corner(self):
        mask = np.ones((4, 10), dtype=np.uint8)
        mask[1, 1] = 0
        tifffile.imwrite(self.folder / "mask.tif", mask)
        result = audit(self.folder)
        self.assertEqual((result["cells"], result["pairs"]), (1, 0))
        with self.assertRaises(ValueError):
            apply_mask(np.ones((2, 5), bool), np.ones((2, 4)))

    def test_bad_input(self):
        (self.folder / "mask.png").write_bytes(b"x")
        with self.assertRaises(ValueError):
            read_mesh(self.folder)

    def test_swap_in_regions(self):
        pairs = [
            {"source": [i, j], "target": [k, l], "edge": 0, "ticks": w}
            for i, j, k, l, w in [(0, 0, 5, 6, 3), (6, 5, 0, 1, 17), (1, 0, 20, 22, 1)]
        ]
        r = groups(pairs)
        self.assertEqual([len(g) for g in r], [2, 1])
        self.assertEqual(r[0][0]["ticks"], 17)


if __name__ == "__main__":
    unittest.main()
