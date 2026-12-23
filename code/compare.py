#!/usr/bin/env python3
"""Compare the lottery-menu mechanism M with its own deterministic four-corner restriction D."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from src.mechanism import (
    LotteryMenuMechanism,
    ZERO,
    closed_demand_poly,
    compact_menu,
    menu_expected_revenue,
    select_best,
)
from src.poly_utils import require, twice_area
from src.verify_base import S, T
from verify import CERTIFIED_REVENUE


def corners(mech: LotteryMenuMechanism, w: tuple[F, F]):
    """Return the four deterministic corner options of M(w) in physical item labels."""
    return [z for z in mech.menu(w) if z[0] in (0, 1) and z[1] in (0, 1)]


def deterministic(mech: LotteryMenuMechanism, v: tuple[F, F], w: tuple[F, F]):
    return select_best(corners(mech, w), v), select_best(corners(mech, v), w)


def ledger(report: dict) -> dict:
    """Certify an outward-rounded revenue interval for D and lower-bound Rev(M) - Rev(D)."""
    b, c = report["base"], report["components"]
    require(report["status"] == "PASS", "need a completed proof")
    total = sum(F(x) for x in c.values())
    require(total == F(report["certified_revenue_rational"]) >= CERTIFIED_REVENUE, "total")
    require(total == F(b["cash"][0]), "base ledger")
    interval = [F(b["four_corner_units"][i], S) + F(b["weak_and_fee_units"][i], T) for i in range(2)]
    lottery = F(b["upper_edge_units"][0], S)
    require(interval[0] + lottery == total and interval[0] <= interval[1], "corner ledger")
    gain = total - interval[1]
    require(gain > 0, "comparison")
    return {
        "corners_interval": interval,
        "gain_lower": gain,
        "gain_ppm_floor_2digits": (gain * 10**8 // 1) / 100,
    }


def diagram(four, full) -> str:
    """Exact demand polygons. Only the final TikZ coordinates use decimals."""
    lines = [r"\begin{tikzpicture}[x=1cm,y=1cm,font=\small]"]

    def coord(x, y):
        return f"({float((x - F('.78')) * 25):.7f},{float((y - F('.12')) * 10):.7f})"

    for panel, menu in enumerate((four, full)):
        opt = compact_menu(menu)
        lines += [
            r"\begin{scope}[xshift=" + str(7 * panel) + "cm]",
            r"\begin{scope}",
            r"\clip (0,0) rectangle (5.5,4.5);",
        ]
        for q in opt:
            poly = closed_demand_poly(opt, q)
            if len(poly) < 3 or twice_area(poly) <= 0:
                continue
            color = (
                "gray!6"
                if q == ZERO
                else "blue!14"
                if q[:2] == (1, 1)
                else "teal!24"
                if q[:2] == (1, 0)
                else "orange!" + str(25 + int(60 * q[1]))
            )
            lines.append(
                r"\path[fill="
                + color
                + r",draw=ink!75,line width=.23pt] "
                + " -- ".join(coord(x, y) for x, y in poly)
                + " -- cycle;"
            )
        lines += [
            r"\end{scope}",
            r"\draw[ink] (0,0) rectangle (5.5,4.5);",
            r"\node at (2.75,4.86) {\textbf{" + ("Four corners" if not panel else "Lottery menu") + "}};",
            r"\node[ink] at (1.15,1.20) {Exit};",
            r"\node[ink] at (4.55,3.94) {Bundle};",
            r"\node[ink] at (4.67,0.35) {Item 1};",
            r"\fill[red!65!black] (3.25,2.30) circle (2.2pt);",
            r"\draw[->,red!65!black] (1.85,2.30) -- (3.08,2.30);",
            r"\node[left,red!65!black] at (1.9,2.3) {$v$};",
            r"\node at (2.75,-.74) {Value for item 1};",
            r"\node[rotate=90] at (-1.06,2.25) {Value for item 2};",
        ]
        for x in ("0.80", "0.85", "0.90", "0.95", "1.00"):
            lines.append(r"\draw " + coord(F(x), F(".12")) + r" -- +(0,-.08) node[below,font=\footnotesize] {" + x + "};")
        for y in ("0.15", "0.25", "0.35", "0.45", "0.55"):
            lines.append(r"\draw " + coord(F(".78"), F(y)) + r" -- +(-.08,0) node[left,font=\footnotesize] {" + y + "};")
        lines.append(r"\end{scope}")
    return "\n".join(lines + [r"\end{tikzpicture}"]) + "\n"


def example(figure: Path | None) -> dict:
    mech = LotteryMenuMechanism()
    v, w = (F(".91"), F(".35")), (F(".86"), F(".42"))
    four, full = corners(mech, w), mech.menu(w)
    require(four == [z for z in full if z[0] in (0, 1) and z[1] in (0, 1)], "example corner prices differ")
    d, m = deterministic(mech, v, w), mech.evaluate_profile(v, w)
    require(d == (ZERO, ZERO) and m[1] == ZERO and m[0][:2] == (1, F(".306006")), "profile")
    r0, r1 = map(menu_expected_revenue, (four, full))
    if figure:
        figure.write_text(diagram(four, full))
    hull = compact_menu(full)
    n_frac = sum(
        1
        for q in hull
        if not (q[0] in (0, 1) and q[1] in (0, 1)) and twice_area(closed_demand_poly(hull, q)) > 0
    )
    return {
        "v": v,
        "w": w,
        "forward_corners": four,
        "reverse_corners": corners(mech, v),
        "deterministic": d,
        "lottery": m,
        "utility": v[0] + v[1] * m[0][1] - m[0][2],
        "active_fractional_strips": n_frac,
        "corners_revenue": r0,
        "lottery_revenue": r1,
        "row_gain": r1 - r0,
        "approximate": [float(x) for x in (r0, r1, r1 - r0)],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--figure", type=Path, help="write the TikZ comparison used in the paper")
    ap.add_argument("--report", type=Path, help="read a fresh full verification JSON for the global comparison")
    args = ap.parse_args()
    out = {"example": example(args.figure)}
    if args.report:
        out["global_comparison"] = ledger(json.loads(args.report.read_bytes()))
    print(json.dumps(out, default=str, indent=2))
