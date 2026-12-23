"""Exact rational evaluator for the piecewise-affine opponent-contingent lottery-menu mechanism M."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json

from . import base_partition as bp
from .geometry import DATA_DIR, roots, tariffs_path
from .poly_utils import HOMOG_SQUARE, ZERO, h_clips, h_guard, h_poly_area, require

Q = 10**6
RES = F(2, 3)
MONO = F(861928813, 10**9)


def det(a, b, c) -> F:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def bary(t, v):
    d = det(*t)
    return (det(v, t[1], t[2]) / d, det(t[0], v, t[2]) / d, det(t[0], t[1], v) / d)


def half(t, g: int, s: int):
    j = (g + 1) % 3
    k = (g + 2) % 3
    m = tuple((x + y) / 2 for x, y in zip(t[j], t[k]))
    return (t[g], m, t[k]) if s else (t[g], t[j], m)


@lru_cache(None)
def archive_index():
    rows = [list(map(int, line.split())) for line in (DATA_DIR / "upper.index").read_text().splitlines()]
    return {i: (a, b, n) for i, a, b, n in rows}


@lru_cache(maxsize=64)
def root_archive(r: int):
    splits, rows = {}, {}
    if r not in archive_index():
        return splits, rows
    lo, hi, n = archive_index()[r]
    with tariffs_path().open("rb") as f:
        f.seek(lo)
        for _ in range(n):
            pos = f.tell()
            r0, k = map(int, f.readline().split(None, 2)[:2])
            require(r0 == r, "tariff record root mismatch")
            rows[k] = pos
            while k:
                k, d = divmod(k, 8)
                ax = (d - 1) // 2
                if k in splits:
                    require(splits[k] == ax, "inconsistent tree split")
                    break
                splits[k] = ax
        require(f.tell() == hi, "tariff byte offset mismatch")
    return splits, rows


@lru_cache(None)
def _geo_bins():
    bins = defaultdict(list)
    for i, (t, *_) in enumerate(roots()):
        for a in range(max(0, min(int(64 * x) for x, _ in t)), min(63, max(int(64 * x) for x, _ in t)) + 1):
            for b in range(max(0, min(int(64 * y) for _, y in t)), min(63, max(int(64 * y) for _, y in t)) + 1):
                bins[a, b].append(i)
    return bins


@lru_cache(None)
def _marks():
    g = defaultdict(dict)
    for r, depth, k, *fees in json.loads((DATA_DIR / "affine_tariffs.json").read_bytes())["cells"]:
        for j in range(k * 4 ** (3 - depth), (k + 1) * 4 ** (3 - depth)):
            g[r][j] = fees
    return g


def base_menu(w: tuple[F, F]):
    """Evaluate the canonical menu (4 corners + dyadic upper-edge quotes) at sorted w1 >= w2."""
    if max(w) <= F(".51") and sum(w) <= F(".855"):
        return [ZERO, (F(1), F(0), RES), (F(0), F(1), RES), (F(1), F(1), MONO)]
    if w[0] == 1 or w[1] == 0 or w[0] == w[1]:
        return [ZERO]
    for r in _geo_bins()[int(w[0] * 64), int(w[1] * 64)]:
        tri, forms, *_ = roots()[r]
        if min(bary(tri, w)) > 0:
            break
    else:
        return [ZERO]
    core = [bp.val(f, w) for f in forms]
    t = tri
    splits, pos = root_archive(r)
    path = 0
    while path in splits:
        g = splits[path]
        b = bary(t, w)
        diff = b[(g + 1) % 3] - b[(g + 2) % 3]
        if not diff:
            return [ZERO]
        s = int(diff < 0)
        t = half(t, g, s)
        path = 8 * path + 2 * g + 1 + s
    if r in _marks():
        for k, sub in enumerate(bp.tiles(tri, 3)):
            if min(bary(sub, w)) > 0:
                fe = _marks()[r].get(k, [0, 0, 0])
                core = [v + F(x, 10**6) * F(400, 399) for v, x in zip(core, fe)]
                break
    a, b, p = core
    menu = [ZERO, (F(1), F(0), a), (F(0), F(1), b), (F(1), F(1), p)]
    if path in pos:
        weights = bary(t, w)
        with tariffs_path().open("rb") as f:
            f.seek(pos[path])
            z = iter(map(int, f.readline().split()))
        require((next(z), next(z)) == (r, path), "tariff coordinates")
        next(z)
        for j in range(2):
            for _ in range(next(z)):
                s = F(next(z), Q)
                d = sum(wi * next(z) for wi in weights) * F(400, 399 * 10**12)
                price = (1 - s) * core[j] + s * p - d
                menu.append((F(1), s, price) if j == 0 else (s, F(1), price))
    return menu


def ordered_menu(menu):
    def key(o):
        x, y, p = o
        return (0 if x == y == 0 else 1 if (x, y) == (1, 0) else 2 if (x, y) == (0, 1) else 3, x, y, p)

    return sorted(dict.fromkeys(menu), key=key)


def compact_menu(menu):
    """Prune dominated offers along each full-allocation edge."""
    prices = {}
    for x, y, p in menu:
        prices[x, y] = min(prices.get((x, y), p), p)
    keep = {(x, y, p) for (x, y), p in prices.items() if x != 1 and y != 1}
    for j in (0, 1):
        pts = sorted((q[1 - j], p) for q, p in prices.items() if q[j] == 1)
        hull = []
        for t, p in pts:
            while len(hull) >= 2:
                a, b = hull[-2]
                c, d = hull[-1]
                if (c - a) * (p - d) > (d - b) * (t - c):
                    break
                hull.pop()
            hull.append((t, p))
        for s, p in hull:
            keep.add((F(1), s, p) if j == 0 else (s, F(1), p))
    return ordered_menu(keep)


def menu_expected_revenue(menu) -> F:
    ops = compact_menu(menu)
    ar = [h_poly_area(h_clips(HOMOG_SQUARE, [h_guard(t, z) for z in ops if z != t])) for t in ops]
    require(sum(ar) == 1, "conditional demand partition")
    return sum((t[2] * v for t, v in zip(ops, ar)), F(0))


def closed_demand_poly(menu, t):
    h = h_clips(HOMOG_SQUARE, [h_guard(t, z) for z in menu if z != t])
    return [(F(x, z), F(y, z)) for x, y, z in h]


def select_best(menu, v):
    return max(menu, key=lambda o: o[0] * v[0] + o[1] * v[1] - o[2])


class LotteryMenuMechanism:
    """Pointwise-executable piecewise-affine opponent-contingent lottery-menu mechanism M on [0,1]^4."""

    @lru_cache(maxsize=128)
    def menu(self, w: tuple[F, F], optimized: bool = False):
        """Return the ordered opponent-contingent menu M(w) = [(q1, q2, price), ...] for any w in [0,1]^2."""
        del optimized  # Base mechanism has no post-hoc row search.
        w = (F(w[0]), F(w[1]))
        swap = w[0] < w[1]
        can = w[::-1] if swap else w
        m = list(base_menu(can))
        if swap:
            m = [(y, x, p) for x, y, p in m]
            if len(m) >= 4:
                m[1], m[2] = m[2], m[1]
        return m

    def _one_orientation(self, v: tuple[F, F], w: tuple[F, F]):
        return select_best(self.menu(w), v)

    def buyer_outcome(self, v: tuple[F, F], w: tuple[F, F]) -> tuple[F, F, F]:
        """Return (x_1, x_2, payment) for a buyer reporting v against rival report w."""
        v = (F(v[0]), F(v[1]))
        w = (F(w[0]), F(w[1]))
        require(all(0 <= c <= 1 for c in (*v, *w)), "report outside [0,1]^2")
        one = self._one_orientation(v, w)
        two = self._one_orientation(v[::-1], w[::-1])
        return (F(one[0] + two[1], 2), F(one[1] + two[0], 2), F(one[2] + two[2], 2))

    def evaluate_profile(self, v1: tuple[F, F], v2: tuple[F, F]) -> tuple[tuple[F, F, F], tuple[F, F, F]]:
        """Evaluate joint outcome ((x11, x12, p1), (x21, x22, p2)) at report profile (v1, v2) in [0,1]^4."""
        out1 = self.buyer_outcome(v1, v2)
        out2 = self.buyer_outcome(v2, v1)
        require(all(out1[j] + out2[j] <= 1 for j in (0, 1)), "unit-supply violation")
        return out1, out2
