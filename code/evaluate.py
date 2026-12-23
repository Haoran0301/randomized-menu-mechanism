#!/usr/bin/env python3
"""
Standalone evaluator for the piecewise-affine opponent-contingent lottery-menu mechanism M
in the two-bidder, two-item Uniform[0,1] DSIC auction.

Examples:
  # Evaluate joint allocations & payments at buyer 1 = (0.91, 0.35), buyer 2 = (0.86, 0.42):
  python3 evaluate.py 0.91 0.35 0.86 0.42

  # Print the opponent-contingent menu M(w) induced by opponent w = (0.86, 0.42):
  python3 evaluate.py --menu 0.86 0.42
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json

from src.mechanism import LotteryMenuMechanism, compact_menu
from src.poly_utils import require


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate the 2x2 Uniform DSIC lottery-menu mechanism M.")
    parser.add_argument(
        "coords",
        type=F,
        nargs="+",
        help="Four coordinates (v11 v12 v21 v22) in [0,1]^4, or two coordinates (w1 w2) with --menu.",
    )
    parser.add_argument(
        "--menu",
        action="store_true",
        help="Inspect the opponent-contingent menu M(w1, w2) instead of a 4D profile.",
    )
    parser.add_argument("--json", action="store_true", help="Emit machine-readable JSON output.")
    args = parser.parse_args()

    if any(x < 0 or x > 1 for x in args.coords):
        parser.error("coordinates must be in [0,1]")
    mech = LotteryMenuMechanism()

    if args.menu:
        if len(args.coords) != 2:
            parser.error("--menu requires exactly 2 coordinates: w1 w2")
        w = (args.coords[0], args.coords[1])
        raw_menu = mech.menu(w)
        pruned = compact_menu(raw_menu)
        if args.json:
            print(json.dumps({
                "opponent": [str(w[0]), str(w[1])],
                "total_options": len(raw_menu),
                "extreme_options": len(pruned),
                "menu": [{"q1": float(q1), "q2": float(q2), "price": float(p), "exact": [str(q1), str(q2), str(p)]} for q1, q2, p in pruned],
            }, indent=2))
        else:
            print(f"Opponent report w = ({float(w[0]):.6f}, {float(w[1]):.6f})")
            print(f"Menu options: {len(raw_menu)} posted ({len(pruned)} extreme options on lower hull):")
            for q1, q2, p in pruned:
                print(f"  q = ({float(q1):.6f}, {float(q2):.6f})  @  price = {float(p):.8f}")
        return

    if len(args.coords) != 4:
        parser.error("Profile evaluation requires 4 coordinates: v11 v12 v21 v22 (or 2 with --menu)")

    v1 = (args.coords[0], args.coords[1])
    v2 = (args.coords[2], args.coords[3])
    o1, o2 = mech.evaluate_profile(v1, v2)
    u1 = v1[0] * o1[0] + v1[1] * o1[1] - o1[2]
    u2 = v2[0] * o2[0] + v2[1] * o2[1] - o2[2]

    m1 = mech.menu(v2)
    m2 = mech.menu(v1)
    max_u1 = max(v1[0] * q1 + v1[1] * q2 - p for q1, q2, p in m1)
    max_u2 = max(v2[0] * q1 + v2[1] * q2 - p for q1, q2, p in m2)
    require(u1 == max_u1 and u1 >= 0, "Buyer 1 menu utility/IR check failed")
    require(u2 == max_u2 and u2 >= 0, "Buyer 2 menu utility/IR check failed")
    require(o1[0] + o2[0] <= 1 and o1[1] + o2[1] <= 1, "Pointwise unit-supply check failed")

    if args.json:
        print(json.dumps({
            "buyer1": {"v": [str(v1[0]), str(v1[1])], "q": [str(o1[0]), str(o1[1])], "payment": str(o1[2]), "utility": str(u1)},
            "buyer2": {"v": [str(v2[0]), str(v2[1])], "q": [str(o2[0]), str(o2[1])], "payment": str(o2[2]), "utility": str(u2)},
            "item_totals": [str(o1[0] + o2[0]), str(o1[1] + o2[1])],
            "total_payment_float": float(o1[2] + o2[2]),
        }, indent=2))
    else:
        print(f"Profile: v1 = ({float(v1[0]):.6f}, {float(v1[1]):.6f}),  v2 = ({float(v2[0]):.6f}, {float(v2[1]):.6f})")
        print(f"  Buyer 1: q1 = ({float(o1[0]):.6f}, {float(o1[1]):.6f}),  p1 = {float(o1[2]):.8f},  u1 = {float(u1):.8f}")
        print(f"  Buyer 2: q2 = ({float(o2[0]):.6f}, {float(o2[1]):.6f}),  p2 = {float(o2[2]):.8f},  u2 = {float(u2):.8f}")
        print(f"  Supply : x11+x21 = {float(o1[0]+o2[0]):.6f} <= 1,  x12+x22 = {float(o1[1]+o2[1]):.6f} <= 1  [Menu utility, IR, supply OK here]")


if __name__ == "__main__":
    main()
