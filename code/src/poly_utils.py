"""Exact rational homogeneous polygon clipping and four-corner row revenue."""
from __future__ import annotations

from fractions import Fraction as F
from math import gcd, lcm

ZERO = (F(0), F(0), F(0))
HOMOG_SQUARE = [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def twice_area(p) -> F:
    return sum((x * t - y * s for (x, y), (s, t) in zip(p, p[1:] + p[:1])), F(0))


def four_corner_revenue(a, b, p):
    """Closed-form single-row expected revenue of a 4-option deterministic menu (a, b, p)."""
    return a * (1 - a) * (p - a) + b * (1 - b) * (p - b) + p * ((1 - p + a) * (1 - p + b) - (a + b - p) ** 2 / 2)


def homogeneous(values):
    ds = [F(t) for t in values]
    d = lcm(*(t.denominator for t in ds))
    nums = [int(d * t) for t in ds]
    g = gcd(*nums)
    return tuple(t // (g or 1) for t in nums)


def h_line(a, b, c):
    return homogeneous((a, b, c))


def h_dot(h, z) -> int:
    return h[0] * z[0] + h[1] * z[1] + h[2] * z[2]


def h_cut(p, h):
    if not p:
        return []
    ds = [h_dot(h, z) for z in p]
    if min(ds) >= 0:
        return p
    if max(ds) < 0:
        return []
    q = []
    a = p[-1]
    da = ds[-1]
    for b, db in zip(p, ds):
        if (da < 0 < db) or (db < 0 < da):
            val = [db * a[j] - da * b[j] for j in range(3)]
            g = gcd(*val) * (1 if val[2] > 0 else -1)
            q.append(tuple(c // g for c in val))
        if db >= 0:
            q.append(b)
        a, da = b, db
    return list(dict.fromkeys(q))


def h_clips(p, hs):
    for h in hs:
        p = h_cut(p, h)
        if not p:
            break
    return p


def h_poly_area(p) -> F:
    return sum((F(a[0] * b[1] - a[1] * b[0], a[2] * b[2]) for a, b in zip(p, p[1:] + p[:1])), F(0)) / 2


def h_guard(a, b):
    return h_line(a[0] - b[0], a[1] - b[1], b[2] - a[2])
