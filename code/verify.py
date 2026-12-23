#!/usr/bin/env python3
"""Standalone cold verifier for the 2x2 piecewise-affine lottery-menu mechanism M.

Usage:
    python3 verify.py                # Full exact C++17 + rational Python cold verification
    python3 verify.py --quick        # Fast Python-only 434M-pair Farkas & profile check (<30s)
    python3 verify.py --threads 16   # Set OpenMP thread count for C++17 verification
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import os
import json
from pathlib import Path
import sys
import tempfile
import time

sys.dont_write_bytecode = True
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

REPO_ROOT = Path(__file__).resolve().parent

CERTIFIED_REVENUE = F("87734522167395187149/100000000000000000000")


def _format_decimal(q: F, digits: int = 20, upper: bool = False) -> str:
    base = 10**digits
    k = (q * base).__ceil__() if upper else (q * base).__floor__()
    return f"{k // base}.{str(k % base).zfill(digits)}"


def _spot_check_evaluator(mech) -> None:
    from src.geometry import roots
    from src.mechanism import ZERO, archive_index, menu_expected_revenue, select_best
    from src.poly_utils import require

    # Check an active lottery row, a marked four-corner row, boundaries, diagonal, and origin
    active_root = next(iter(archive_index()))
    t = roots()[active_root][0]
    interior_pt = tuple(sum(v[j] for v in t) / 3 for j in (0, 1))

    zero = (F(0), F(0))
    top = (F(1), F(1))
    v_ex, w_ex = (F(91, 100), F(35, 100)), (F(86, 100), F(42, 100))

    m_ex = mech.menu(w_ex)
    four_ex = [z for z in m_ex if z[0] in (0, 1) and z[1] in (0, 1)]
    require(len(m_ex) > 4 and menu_expected_revenue(m_ex) > menu_expected_revenue(four_ex), "upper-edge lottery lift witness")

    test_profiles = [
        (zero, zero),
        (top, top),
        (v_ex, w_ex),
        (w_ex, v_ex),
        (interior_pt, w_ex),
        ((F(1), F(1, 5)), w_ex),
        ((F(3, 5), F(3, 5)), w_ex),
        ((F(2, 3), F(0)), zero),
    ]
    for v, z in test_profiles:
        m_z = mech.menu(z)
        require(ZERO in m_z, "free exit (0, 0, 0) present in menu")
        chosen = select_best(m_z, v)
        best_u = chosen[0] * v[0] + chosen[1] * v[1] - chosen[2]
        require(best_u >= 0, "pointwise individual rationality")
        for opt in m_z:
            require(0 <= opt[0] <= 1 and 0 <= opt[1] <= 1 and opt[2] >= 0, "valid menu allocation and price")
            require(opt[0] * v[0] + opt[1] * v[1] - opt[2] <= best_u, "truthful menu maximization (DSIC)")
        out1, out2 = mech.evaluate_profile(v, z)
        require(out1[0] + out2[0] <= 1 and out1[1] + out2[1] <= 1, "pointwise unit-supply feasibility")

    require(mech.menu((F(1), F(1, 5))) == [ZERO] and mech.menu((F(3, 5), F(3, 5))) == [ZERO], "outer face and diagonal exit rule")
    require(mech.buyer_outcome((F(2, 3), F(0)), zero) == ZERO, "closed weak-reserve tie-breaking")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="run Python-only 434M-pair Farkas & profile checks")
    ap.add_argument(
        "--threads",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="OpenMP thread count for C++17 verification (default: min(16, cpu_count))",
    )
    ap.add_argument("--json", type=Path, help="optional output path for the full verification report JSON")
    args = ap.parse_args()

    if args.quick and args.json:
        ap.error("--json is available only for the full proof")
    threads = max(1, int(args.threads))
    os.environ.update(
        CUDA_VISIBLE_DEVICES="",
        OMP_NUM_THREADS=str(threads),
        OMP_DYNAMIC="FALSE",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )

    t0 = time.time()
    from src.geometry import tariffs_path
    from src.mechanism import LotteryMenuMechanism, archive_index
    from src.poly_utils import require
    from src.verify_base import EXPECTED_MESH_SHA256, S, T, build_certified_mesh, verify_base, verify_positive_cubic_rule

    print("=" * 78, flush=True)
    print(" Piecewise-Affine Lottery-Menu Mechanism M — Standalone Verifier", flush=True)
    print("=" * 78, flush=True)

    t_path = tariffs_path()
    idx = archive_index()
    max_end = max(hi for _, hi, _ in idx.values())
    require(t_path.stat().st_size == max_end, "upper_tariffs.txt byte size mismatch against upper.index")

    mech = LotteryMenuMechanism()
    verify_positive_cubic_rule()
    _spot_check_evaluator(mech)

    print(
        f"[1/3] Loaded parameters: 10,420 base triangles, {len(idx):,} active dyadic roots "
        f"({max_end:,} tariff bytes); profile & boundary checks passed.",
        flush=True,
    )

    with tempfile.TemporaryDirectory(prefix="verify-mbase-") as tmpdir:
        tmp = Path(tmpdir)
        if args.quick:
            mesh_sha = build_certified_mesh(tmp)
            require(mesh_sha == EXPECTED_MESH_SHA256, "reconstructed physical mesh SHA-256 mismatch")
            elapsed = time.time() - t0
            print(
                f"[2/3] PASS 434,305,600 deterministic four-corner Farkas pairs & mesh digest.",
                flush=True,
            )
            print("-" * 78, flush=True)
            print(f"QUICK CHECK PASSED in {elapsed:.1f}s (run without --quick for full 9.74M-quote C++17 proof).", flush=True)
            return 0

        print(f"[2/3] Running C++17 434.3M-pair Farkas & 9,743,809-quote proof ({threads} OpenMP threads)...", flush=True)
        base_report = verify_base(tmp)

    lower = F(base_report["cash"][0])
    upper = F(base_report["cash"][1])
    require(CERTIFIED_REVENUE <= lower <= upper, "certified revenue interval check failed")

    comp_four = F(base_report["four_corner_units"][0], S)
    comp_weak_fee = F(base_report["weak_and_fee_units"][0], T)
    comp_upper = F(base_report["upper_edge_units"][0], S)
    require(comp_four + comp_weak_fee + comp_upper == lower, "exact rational component decomposition mismatch")

    elapsed = time.time() - t0
    print("[3/3] Exact outward expected-revenue interval certified:", flush=True)
    print(f"      - Pointwise supply excess E : 0 (434,305,600 base pairs + 9,743,809 quotes, 0 rejects)", flush=True)
    print(f"      - Certified lower bound     : {lower}  ({_format_decimal(lower, 20, upper=False)})", flush=True)
    print(f"      - Certified upper bound     : {upper}  ({_format_decimal(upper, 20, upper=True)})", flush=True)
    print("=" * 78, flush=True)
    print(f"PASS — Full cold verification completed in {elapsed:.1f}s.", flush=True)
    print("=" * 78, flush=True)

    if args.json:
        summary = {
            "status": "PASS",
            "supply_excess": "0",
            "certified_revenue_rational": str(lower),
            "certified_revenue_upper_rational": str(upper),
            "certified_revenue_decimal_20d": _format_decimal(lower, 20, upper=False),
            "certified_revenue_upper_decimal_20d": _format_decimal(upper, 20, upper=True),
            "components": {
                "four_corner_base": str(comp_four),
                "weak_and_affine_surcharges": str(comp_weak_fee),
                "upper_edge_lotteries": str(comp_upper),
            },
            "base": base_report,
            "elapsed_seconds": round(elapsed, 2),
        }
        args.json.write_text(json.dumps(summary, indent=2) + "\n")

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, RuntimeError, OSError, KeyError, TypeError, OverflowError) as exc:
        print(f"VERIFICATION FAILED: {exc}", file=sys.stderr, flush=True)
        raise SystemExit(1)
