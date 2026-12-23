"""Two-bidder deterministic benchmark with one deduction and monopoly restoration."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O. The interval computations use assertions.")

import curve
import prices
import broad
import integrals

DEDUCTION = F(1, 200000)
PANEL_COUNT = 8192
WIDTH = F(1, 250000)
ZERO = (0, 0, 0)


def outcome(v, w):
    """Rational reports, in fixed bidder and item order. Return two (q1, q2, p) triples."""
    v, w = [tuple(sp.Rational(z) for z in t) for t in (v, w)]
    if len(v) != 2 or len(w) != 2 or not all(0 <= z <= 1 for z in (*v,*w)):
        raise ValueError("Expected two reports in the unit square")
    c = sp.Rational(DEDUCTION)
    if max(w) <= sp.Rational(1,2) and sum(w) <= prices.Q:
        offers = [ZERO, (1,0,prices.A), (0,1,prices.A), (1,1,prices.Q)]
        first = max(offers, key=lambda o: v[0]*o[0]+v[1]*o[1]-o[2])
        second = ZERO
    else:
        x,y = v
        shifted = max(x-c,0), y
        q,t,p = curve.outcome(shifted,w)
        first = (q,t,p+c*q) if x > c else (0,t,p)
        second = curve.outcome(w,shifted)
    assert all(first[j]+second[j] <= 1 for j in (0,1))
    for types, row in ((v,first),(w,second)):
        assert types[0]*row[0]+types[1]*row[1] >= row[2] >= 0
    return first,second


def compute():
    """Recompute the price curve and corrections without reading archived bounds."""
    before = curve.certificate(PANEL_COUNT)
    old_lo, old_hi = map(F,before)
    broad.check_wing_range()
    nodes = integrals.tables(PANEL_COUNT)
    keys = ("lower_edge_revenue","upper_edge_revenue","row_integral")
    terms, counts = {}, {}
    for key in keys:
        terms[key], counts[key] = integrals.integrate(key,WIDTH,nodes)
    low,high,row = [tuple(map(F,terms[k])) for k in keys]
    assert all(a <= b for a,b in (low,high,row))
    slope = row[0]+low[0]-high[1], row[1]+low[1]-high[0]
    c = DEDUCTION
    assert 0 < c < 1-curve.baseline.RADIUS
    gain = tuple(c*b-c*c+F(2,3)*c**3 for b in slope)
    area = sp.Rational(1,12)+sp.sqrt(2)/9
    restore = [c*c*a for a in prices.enclose(area)]
    enclose = prices.enclosure_json
    middle = enclose(old_lo+gain[0],old_hi+gain[1])
    final = enclose(*(F(m)+r for m,r in zip(middle,restore)))
    assert 0 < F(final[0]) <= F(final[1]) < 2
    return dict(deduction=str(c), panels=PANEL_COUNT, integral_width=str(WIDTH),
                reference_revenue=before, integrals=terms, evaluations=counts,
                slope=enclose(*slope), deduction_gain=enclose(*gain),
                after_deduction=middle, restoration_gain=enclose(*restore),
                revenue=final)


def compare(result, report):
    """Use the lower bound in a freshly generated full randomized verification report."""
    data = json.loads(report.read_bytes())
    if data.get("status") != "PASS" or data.get("supply_excess") != "0":
        raise ValueError("Expected the full verification report")
    lower = F(data["certified_revenue_rational"])
    assert lower == sum(map(F,data["components"].values()))
    upper = F(result["revenue"][1])
    gap = lower-upper
    units = gap*10**8//1
    return dict(randomized_lower=str(lower), deterministic_upper=str(upper),
                gap_lower=str(gap), gap_decimal_floor=prices.decimal_endpoint(gap),
                gap_ppm_floor=f"{units//100}.{units%100:02d}" if gap >= 0 else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--profile", nargs=4, type=F, metavar=("V1","V2","W1","W2"))
    group.add_argument("--report", type=Path, help="Full randomized verification JSON")
    args = parser.parse_args()
    if args.profile:
        rows = outcome(args.profile[:2],args.profile[2:])
        result = [dict(allocation=[int(x),int(y)],payment=str(p)) for x,y,p in rows]
    else:
        result = compute()
        if args.report:
            result["comparison"] = compare(result,args.report)
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
