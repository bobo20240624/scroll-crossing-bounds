"""Exact edge vs quadrilateral predicate. No dependencies beyond Python."""

from itertools import combinations

TICKS = 4096


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm1(v):
    return sum(map(abs, v))


def integer_grid(points):
    """Scale binary floats and a 1/4096 voxel step to a common integer grid."""
    ratios = [[float(x).as_integer_ratio() for x in p] for p in points]
    scale = max(TICKS, max(q for p in ratios for _, q in p))
    return [tuple(a * (scale // b) for a, b in p) for p in ratios], scale


def edge_bound(p, q, quad):
    """Return conservative motion in ticks. None means no proof, zero is exact only.

    The directed segment p->q must be a nonincident mesh edge. The four
    corners must be in cyclic order. No geometric tolerances enter the test.
    """
    (p, q, *corners), scale = integer_grid([p, q, *quad])
    u = sub(q, p)
    v = [sub(x, p) for x in corners]
    constraints = []
    sign = 0
    for b, c in zip(v, v[1:] + v[:1]):
        bc = cross(b, c)
        d = dot(u, bc)
        if not d or d * sign < 0:
            return None
        sign = 1 if d > 0 else -1
        # Each difference vector moves by at most t = 2*r in each axis.
        first = norm1(bc) + norm1(cross(c, u)) + norm1(cross(u, b))
        second = 2 * (norm1(u) + norm1(b) + norm1(c))
        constraints.append((abs(d), first, second))

    # For either endpoint seek a direction pointing strictly toward both
    # the other endpoint and every quad corner. The directions need not match.
    normals = [u] + [cross(sub(b, a), sub(c, a)) for a, b, c in combinations(v, 3)]
    gaps = [[], []]
    for normal in normals:
        end = dot(normal, u)
        if end == 0:
            continue
        direction = 1 if end > 0 else -1
        vals = [direction * dot(normal, w) for w in v]
        length = norm1(normal)
        for i, margin in enumerate(
            (min(min(vals), abs(end)), min(abs(end) - max(vals), abs(end)))
        ):
            if margin > 0:
                gaps[i].append((margin, length))
    if not all(gaps):
        return None

    def holds(k):
        t = 2 * k * (scale // TICKS)
        return all(d > t * (a + t * (b + 6 * t)) for d, a, b in constraints) and all(
            any(d > t * s for d, s in choices) for choices in gaps
        )

    low, high = 0, 1
    while holds(high):
        low, high = high, 2 * high
    while low + 1 < high:
        mid = (low + high) // 2
        if holds(mid):
            low = mid
        else:
            high = mid
    return low


def triangle_hit(p, q, triangle):
    """Independent closed-triangle / open-segment reference using Cramer's rule.

    Parallel and coplanar segments do not count. Used as a cross-check at
    the original positions only. A diagonal contact can be on a triangle edge.
    """
    (p, q, a, b, c), _ = integer_grid([p, q, *triangle])
    x, y, z, rhs = sub(b, a), sub(c, a), sub(p, q), sub(p, a)
    det = dot(x, cross(y, z))
    if not det:
        return False
    u = dot(rhs, cross(y, z))
    v = dot(x, cross(rhs, z))
    t = dot(x, cross(y, rhs))
    if det < 0:
        det, u, v, t = -det, -u, -v, -t
    return 0 < t < det and u >= 0 and v >= 0 and u + v <= det


def check_diagonals(p, q, quad):
    a, b, c, d = quad
    return (triangle_hit(p, q, (a, b, c)) or triangle_hit(p, q, (a, c, d))) and (
        triangle_hit(p, q, (a, b, d)) or triangle_hit(p, q, (b, c, d))
    )
