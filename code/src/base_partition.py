"""Binary-space-partition (BSP) 10,420-triangle mesh, Farkas base supply certification, and quadrature."""
from __future__ import annotations

import bisect
from fractions import Fraction as F

B = 10**12
S = 10**18
Z, O = F(0), F(1)
A = F(2, 3)
DOMAIN = [(Z, Z), (O, Z), (O, O)]


def check(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def val(l, p) -> F:
    return l[0] + l[1] * p[0] + l[2] * p[1]


def area(p) -> F:
    return sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1])) / 2


def cut(poly, line):
    out = []
    for i, v in enumerate(poly):
        w = poly[i - 1]
        a, b = val(line, w), val(line, v)
        if a * b < 0:
            t = a / (a - b)
            out.append(tuple(x + t * (y - x) for x, y in zip(w, v)))
        if b >= 0:
            out.append(v)
    return out if len(out) >= 3 and area(out) > 0 else []


def triangles(p):
    for j in range(1, len(p) - 1):
        t = [p[0], p[j], p[j + 1]]
        if area(t) > 0:
            yield t


def _flatten(data, parents):
    if "fan_prices" not in data:
        return parents
    table = data["fan_prices"]
    check(len(table) == len(parents), "fan table size")
    result = []
    for (p, abc), entries in zip(parents, table):
        if entries is None:
            result.append((p, abc))
            continue
        ts = list(triangles(p))
        check(len(entries) == len(ts), "fan count")
        for t, m in zip(ts, entries):
            check(len(m) == 3 and all(len(v) == 3 for v in m), "fan affine prices")
            result.append((t, tuple(tuple(map(F, l)) for l in m)))
    return result


def parent_partition(data):
    tree, leaves = data["tree"], data["leaves"]
    used = set()
    cells = []

    def walk(i, p):
        check(i not in used and 0 <= i < len(tree) and p, "invalid partition")
        used.add(i)
        n = tree[i]
        if type(n) is int:
            check(n == len(cells), "leaf order")
            abc = tuple(tuple(map(F, f)) for f in leaves[n]["prices"])
            check(len(abc) == 3 and all(len(f) == 3 for f in abc), "price dimensions")
            cells.append((p, abc))
            return
        l = tuple(map(F, n[0]))
        check(len(l) == 3 and (l[1] or l[2]), "cut dimension")
        walk(n[1], cut(p, l))
        walk(n[2], cut(p, tuple(-x for x in l)))

    walk(0, DOMAIN)
    check(len(cells) == len(leaves) and len(used) == len(tree) and sum(area(p) for p, _ in cells) == F(1, 2), "coverage")
    return cells


def partition(data):
    return _flatten(data, parent_partition(data))


def flipped(l):
    return (l[0], l[2], l[1])


def orientations(cells):
    for p, abc in cells:
        yield p, abc
        yield [(y, x) for x, y in reversed(p)], (flipped(abc[1]), flipped(abc[0]), flipped(abc[2]))


def _vertices(p, abc):
    return [(x, y, *(val(f, (x, y)) for f in abc)) for x, y in p]


def deterministic_images(cells):
    W, V = [], []
    for p, abc in orientations(cells):
        vs = _vertices(p, abc)
        check(all(0 <= x <= a <= 1 and 0 <= y <= b <= 1 and max(a, b, x + y) <= c <= a + b for x, y, a, b, c in vs), "base bounds")
        W.append([(-a, x + y, x) for x, y, a, b, c in vs])
        V.append([(x, -c, b - c) for x, y, a, b, c in vs])
    return W, V


def _uncovered(W, V, normals):
    N = len(V)
    masks = [(1 << N) - 1] * len(W)
    for n in normals:
        check(len(n) == 3 and all(type(v) is int and v >= 0 for v in n) and any(n), "Farkas direction")
        terms = [(i, k) for i, k in enumerate(n) if k]
        sup = lambda p: max(sum(k * v[i] for i, k in terms) for v in p)
        order = sorted((sup(p), i) for i, p in enumerate(V))
        values = [v for v, _ in order]
        prefix = [0]
        for _, i in order:
            prefix.append(prefix[-1] | (1 << i))
        for j, w in enumerate(W):
            if masks[j]:
                masks[j] &= ~prefix[bisect.bisect_right(values, -sup(w))]
    return masks


def certify_base(cells, normals, specific=()):
    """Verify exact pointwise four-corner unit-supply feasibility across all N^2 oriented root pairs."""
    W, V = deterministic_images(cells)
    N = len(W)
    masks = _uncovered(W, V, normals)
    for i, j, n in specific:
        check(0 <= i < N and 0 <= j < N and masks[i] >> j & 1, "pair witness index")
        check(len(n) == 3 and all(type(k) is int and k >= 0 for k in n) and any(n), "pair Farkas direction")
        sup = lambda p: max(sum(k * x for k, x in zip(n, pt) if k) for pt in p)
        check(sup(W[i]) + sup(V[j]) <= 0, "invalid pair Farkas separation")
        masks[i] ^= 1 << j
    check(not any(masks), "uncovered deterministic pair")
    return N * N


def row(a: F, b: F, p: F) -> F:
    return a * (1 - a) * (p - a) + b * (1 - b) * (p - b) + p * ((1 - p + b) * (1 - p + a) - (a + b - p) ** 2 / 2)


def _triangle_mean(vals):
    ev = lambda weights, den: row(*(sum(w * p[j] for w, p in zip(weights, vals)) / den for j in range(3)))
    v = sum(row(*p) for p in vals) / 30 + F(9, 20) * ev((1, 1, 1), 3)
    for i in range(3):
        for j in range(3):
            if i != j:
                w = [0, 0, 0]
                w[i] = 1
                w[j] = 2
                v += F(3, 40) * ev(w, 3)
    return v


def integrate4(p, abc) -> F:
    return sum(area(tr) * _triangle_mean([tuple(val(k, z) for k in abc) for z in tr]) for tr in triangles(p))


def certified_mesh(cells, ranks, path, minstrong=A, gates=None, lower_planes=None, pair_priority=None, gate_knots=None):
    check(len(ranks) == len(cells), "number of affine ranks")
    reverse, root, reverse_ids, root_ids = [], [], [], []
    for cell, ((poly, abc), rank) in enumerate(zip(cells, ranks)):
        rank = tuple(map(F, rank))
        check(len(rank) == 3, "score dimension")
        flip = [(y, x) for x, y in reversed(poly)]
        reverse_abc = (lower_planes.get(cell, abc[0]), abc[1], abc[2]) if lower_planes else abc
        for sw, (p, fs, r) in enumerate((
            (poly, reverse_abc, rank),
            (flip, (flipped(reverse_abc[1]), flipped(reverse_abc[0]), flipped(reverse_abc[2])), flipped(rank)),
        )):
            active = cut(p, (-minstrong, 1, 0))
            if active:
                reverse.append((active, fs, r))
                reverse_ids.append((cell, sw))
        for tr in triangles(poly):
            root.append((tr, abc, rank))
            root_ids.append(cell)

    def write_vertices(f, p, abc, r):
        for x, y in p:
            vs = [x, y, *(val(l, (x, y)) for l in [*abc, r])]
            check(all(-3 < v < 3 for v in vs), "integer mesh range")
            print(*(v * B // 1 for v in vs), file=f)

    with path.open("w") as f:
        print(len(reverse), file=f)
        for p, abc, r in reverse:
            print(len(p), file=f)
            write_vertices(f, p, abc, r)
        print(len(root), file=f)
        for p, abc, r in root:
            print(area(p) * S // 1, file=f)
            write_vertices(f, p, abc, r)
        if gates is not None:
            check(len(gates) == len(cells), "gate table size")
            print(len(gates), file=f)
            for g_row in gates:
                check(len(g_row) == 4 and all(type(t) is int and 0 <= t <= B for t in g_row), "reciprocal gate limits")
                print(*g_row, file=f)
            for pair in reverse_ids:
                print(*pair, file=f)
            for i in root_ids:
                print(i, file=f)
        if gate_knots is not None and pair_priority is None:
            pair_priority = dict(scale=10**9, groups=[0] * len(cells), group_count=1, coefficients=[])
        if pair_priority is not None:
            check(gates is not None and pair_priority["scale"] == 10**9, "conditional ranking format")
            groups = pair_priority["groups"]
            rows = pair_priority["coefficients"]
            ng = pair_priority["group_count"]
            check(type(ng) is int and 1 <= ng <= 32 and len(groups) == len(cells) and all(type(g) is int and 0 <= g < ng for g in groups), "conditional ranking group")
            used = set()
            print(ng, file=f)
            print(*groups, file=f)
            print(len(rows), file=f)
            for r_row in rows:
                check(len(r_row) == 6 and all(type(x) is int for x in r_row), "conditional rank coefficient")
                side, g, h, c, s, t = r_row
                check(side in (0, 1) and 0 <= g < ng and 0 <= h < ng and (side, g, h) not in used and max(abs(c), abs(s), abs(t)) <= 10**8, "conditional ranking range")
                used.add((side, g, h))
                print(*r_row, file=f)
        if gate_knots is not None:
            check(gates is not None and len(gate_knots) == len(cells), "gate knot table size")
            print(6, file=f)
            for limits, knots in zip(gates, gate_knots):
                check(len(knots) == 24 and all(type(z) is int for z in knots), "gate knot row")
                for axis in (0, 1):
                    C_lim, K_lim = limits[axis * 2 : axis * 2 + 2]
                    pts = knots[axis * 12 : axis * 12 + 12]
                    check(all(0 <= u <= C_lim and 0 <= z <= K_lim for u, z in zip(pts[::2], pts[1::2])), "gate knot bounds")
                print(*knots, file=f)
    return len(reverse), len(root)


def lower_definition(cells, spec):
    if spec is None:
        return {}, {}
    ids = spec["canonical_cells"]
    q = F(spec["q"])
    discount = F(spec["single_discount"])
    entry = F(spec["weak_entry_floor"])
    check(0 < q < 1 and discount > 0 and 0 < entry < 1 and ids == sorted(set(ids)) and all(type(i) is int and 0 <= i < len(cells) for i in ids), "lower patch definition")
    lower, roots_map = {}, {}
    k = 0
    for i, (poly, abc) in enumerate(cells):
        a, _, _ = abc
        if i in ids:
            r = (a[0] - discount, a[1], a[2])
            lower[i] = r
            for v in poly:
                av, bv, pv = (val(l, v) for l in abc)
                unit = val(r, v)
                check(v[0] <= unit <= av < 1 and unit > F(2, 3) and pv - av >= entry and pv - unit <= bv < 1, "lower vertex bounds")
                check(discount * (3 * unit - 2) * entry > 2 * (1 - q), "positive paired lower increment")
        for tri in triangles(poly):
            if i in ids:
                roots_map[k] = (tri, abc, r, q, entry)
            k += 1
    check(bool(roots_map), "empty lower extension")
    return lower, roots_map


def tiles(t, depth: int):
    out = [t]
    for _ in range(depth):
        tmp = []
        for a, b, c in out:
            u, v, h = (tuple((x + y) / 2 for x, y in zip(*l)) for l in ((a, b), (a, c), (b, c)))
            tmp.extend(((a, u, v), (u, b, h), (v, h, c), (u, h, v)))
        out = tmp
    return out
