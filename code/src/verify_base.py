"""Stage 1: Verify the 10,420-triangle base partition and 9,743,809 upper-edge tariff quotes."""
from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
from math import factorial
import os
from pathlib import Path
import subprocess

from . import base_partition as bp
from .geometry import DATA_DIR, MARGIN_H, MARGIN_K, input_faces, roots, tariffs_path
from .poly_utils import require

CPP_DIR = Path(__file__).resolve().parent / "cpp"
S = 10**18
T = 10**20
EXPECTED_MESH_SHA256 = "e6579dad9b280cd73c0da14d1c079ae111be42ac1237a3717d6072a67a54688d"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compile_cpp(src: Path, out: Path, shared: bool = False) -> None:
    args = ["g++", "-O3", "-std=c++17", "-fopenmp"]
    if shared:
        args += ["-fPIC", "-shared"]
    subprocess.run(
        args + [str(src), "-o", str(out)],
        check=True,
        env=dict(os.environ, TMPDIR=str(out.parent)),
    )


def verify_positive_cubic_rule() -> None:
    pts = []
    for j in range(3):
        pts.append((tuple(F(int(i == j)) for i in range(3)), F(1, 20)))
        pts.append((tuple(F(i != j, 2) for i in range(3)), F(2, 15)))
    pts.append(((F(1, 3),) * 3, F(9, 20)))
    for a in range(4):
        for b in range(4 - a):
            for c in range(4 - a - b):
                exact = F(2 * factorial(a) * factorial(b) * factorial(c), factorial(a + b + c + 2))
                require(sum(w * x**a * y**b * z**c for (x, y, z), w in pts) == exact, "cubic rule")


def build_certified_mesh(tmp: Path) -> str:
    doc = json.loads((DATA_DIR / "surface.json").read_bytes())
    cells = input_faces()
    require(len(cells) == 10420, "base root triangle count")
    pairs = bp.certify_base(cells, doc["deterministic_normals"], doc["pair_normals"])
    require(pairs == 434305600, "four-corner oriented pair count")
    lower_spec = json.loads((DATA_DIR / "lower_edge.json").read_bytes())
    lower, _ = bp.lower_definition(cells, lower_spec)
    rev, n = bp.certified_mesh(
        cells,
        doc["affine_ranking"],
        tmp / "physical.mesh",
        F(".64"),
        doc["reciprocal_gates"],
        lower,
        doc["pair_priority"],
        doc["gate_knots"],
    )
    require((rev, n) == (9940, 10420), "certified mesh dimensions")
    with (tmp / "warp.roots").open("w") as f:
        print(len(cells), file=f)
        for tri, _ in cells:
            print(bp.area(tri) * S // 1, min(y for _, y in tri) * 10**12 // 1, file=f)
    return _sha256(tmp / "physical.mesh")


def _verify_area_and_endpoint_caps(tmp: Path) -> None:
    compile_cpp(CPP_DIR / "warp_areas.cpp", tmp / "warp_areas")
    subprocess.run(
        [
            str(tmp / "warp_areas"),
            str(tmp / "warp.roots"),
            str(tariffs_path()),
            str(tmp / "areas"),
            str(10**12 // 400),
        ],
        check=True,
    )
    compile_cpp(CPP_DIR / "endpoint_caps.cpp", tmp / "endpoint_caps")
    with (tmp / "rebuilt_caps.tsv").open("wb") as out:
        subprocess.run([str(tmp / "endpoint_caps"), str(tariffs_path())], stdout=out, check=True)
    require(
        (tmp / "rebuilt_caps.tsv").read_bytes() == (DATA_DIR / "allocation_caps.tsv").read_bytes(),
        "endpoint discount caps mismatch against allocation_caps.tsv",
    )


def _finish_base(tmp: Path, enclosure: list[int], cut: int, nlines: int, nblocks: int) -> dict:
    area_stats = list(map(int, (tmp / "areas").read_text().split()))
    require(len(area_stats) == 6 and area_stats[4:] == [1839512, 9743809], "area closure counts")
    upper = [
        ((enclosure[0] - cut - MARGIN_H * area_stats[1]) / MARGIN_K**5).__floor__(),
        ((enclosure[1] - MARGIN_H * area_stats[2]) / MARGIN_K**5).__ceil__(),
    ]
    corners = [0, 0]
    change = [0, 0]
    weak_area = F(0)
    margins: list[F | None] = [None, None, None]
    active = {int(line.split()[0]) for line in (DATA_DIR / "upper.index").read_text().splitlines()}
    weak_a = F(".51")
    weak_sum = F(".855")
    base_mono_rev = bp.row(F(2, 3), F(2, 3), F(861928813, 10**9))

    def inside_weak(poly):
        for h in ((weak_a, -1, 0), (weak_sum, -1, -1)):
            poly = bp.cut(poly, h) if poly else []
        return poly

    def add_interval(acc: list[int], val: F) -> None:
        acc[0] += val.__floor__()
        acc[1] += val.__ceil__()

    for i, (t, fs, mark, cap, _) in enumerate(roots()):
        p = bp.cut(t, (0, 0, 1))
        if not p:
            continue
        for z in p:
            a, b, P = [bp.val(f, z) for f in fs]
            require(0 <= min(a, b) <= max(a, b) <= 1 and max(a, b) <= P <= a + b, "base corner chamber")
            for j, c in enumerate((a, b)):
                C, V = cap[2 * j : 2 * j + 2]
                q = C / (C + V) if C + V else F(0)
                require(P - c - V > 0, "own weak-coordinate face")
                mm = (c - weak_a, P - weak_sum, (1 - q) * (c - weak_a) + q * (P - weak_sum) - (1 - q) * C)
                require(min(mm) > 0, "weak type strictly below active upper quotes")
                for k, v in enumerate(mm):
                    margins[k] = v if margins[k] is None else min(margins[k], v)
        add_interval(corners, 4 * S * bp.integrate4(p, fs))
        part = inside_weak(p)
        if part:
            require(i not in active, "weak monopoly region overlaps upper archive")
            ar = bp.area(part)
            weak_area += 2 * ar
            add_interval(change, 4 * T * (ar * base_mono_rev - bp.integrate4(part, fs)))
        if any(mark):
            require(i not in active, "marked affine tariff overlaps upper archive")

    used = set()
    subtiles = {}
    for i, d, h, xa, xb, xp in json.loads((DATA_DIR / "affine_tariffs.json").read_bytes())["cells"]:
        require(0 <= d <= 3 and 0 <= h < 4**d and 0 <= min(xa, xb) <= max(xa, xb) <= xp and xp > 0, "affine fee")
        for l in range(h * 4 ** (3 - d), (h + 1) * 4 ** (3 - d)):
            require((i, l) not in used, "overlapping affine fee")
            used.add((i, l))
        t, fs, *_ = roots()[i]
        if (i, d) not in subtiles:
            subtiles[i, d] = bp.tiles(t, d)
        tr = bp.cut(subtiles[i, d][h], (0, 0, 1))

        def priced(poly):
            f2 = [(f[0] + F(x, 10**6) / MARGIN_K, *f[1:]) for f, x in zip(fs, (xa, xb, xp))]
            for z in poly:
                a, b, P = [bp.val(f, z) for f in f2]
                require(0 <= min(a, b) <= max(a, b) <= 1 and max(a, b) <= P <= a + b, "raised corner chamber")
            return bp.integrate4(poly, f2) - bp.integrate4(poly, fs)

        add_interval(change, 4 * T * (priced(tr) - priced(inside_weak(tr))))

    require(weak_area == F(19719, 80000), "canonical weak monopoly area")
    band = [F(c + u, S) + F(d, T) for c, u, d in zip(corners, upper, change)]
    return {
        "cash": list(map(str, band)),
        "four_corner_units": corners,
        "upper_edge_units": upper,
        "weak_and_fee_units": change,
        "weak_area": str(weak_area),
        "upper_quotes": nlines,
        "upper_blocks": nblocks,
        "four_corner_products": 434305600,
    }


def verify_base(tmp: Path) -> dict:
    """Certify base unit-supply feasibility and outward base revenue interval."""
    verify_positive_cubic_rule()
    mesh_sha = build_certified_mesh(tmp)
    require(mesh_sha == EXPECTED_MESH_SHA256, "reconstructed physical mesh SHA-256 mismatch")
    compile_cpp(CPP_DIR / "base_replay.cpp", tmp / "base_replay")

    env = {k: v for k, v in os.environ.items() if not k.startswith("REPLAY_")}
    env.update(
        REPLAY_RELAXED="1",
        REPLAY_AXIS_ONLY="1",
        REPLAY_TOL="1000",
        REPLAY_ROOT_LEDGER=str(tmp / "base.ledger"),
    )
    with tariffs_path().open("rb") as inp, (tmp / "base.stdout").open("wb") as out:
        subprocess.run([str(tmp / "base_replay"), str(tmp / "physical.mesh")], stdin=inp, stdout=out, env=env, check=True)

    _verify_area_and_endpoint_caps(tmp)
    stat = list(map(int, (tmp / "base.stdout").read_text().split()))
    require(len(stat) == 5 and stat[2:] == [9743809, 0, 1839512], "upper tariff count or supply violation")
    ld = [list(map(int, l.split())) for l in (tmp / "base.ledger").read_text().splitlines()]
    require(len(ld) == 10420 and all(len(r) == 8 for r in ld), "base root ledger framing")
    enclosure = [sum(r[j] + r[4 + j] for r in ld) for j in (0, 1)]
    require(enclosure[0] <= stat[0] <= stat[1] <= enclosure[1], "base revenue interval enclosure")
    cut = sum(z[1] + z[5] for z, (tri, _) in zip(ld, input_faces()) if min(y for _, y in tri) < MARGIN_H)
    return _finish_base(tmp, enclosure, cut, stat[2], stat[4])
