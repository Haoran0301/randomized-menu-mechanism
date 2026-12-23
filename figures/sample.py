"""Conditional payments for the comparative plots. Integration across rivals is numerical."""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import json
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'code'), str(ROOT / 'deterministic')]
from src.mechanism import LotteryMenuMechanism, compact_menu, menu_expected_revenue
from src.poly_utils import h_clips, h_guard, h_poly_area, HOMOG_SQUARE, four_corner_revenue, require
import benchmark
import curve
import prices
import integrals as ig

C = benchmark.DEDUCTION
Q = float(prices.Q)
R = float(curve.baseline.RADIUS)
CUTS = sorted({i/40 for i in range(16,41)} | {.5,.51,float(prices.theta),float(curve.baseline.X),
               float(prices.t),2/3,float(prices.C),.86,R})
# Use a single bin below .4. Both bidder-specific rows there are monopoly rows.
CUTS.insert(0,0.)
DEN = 10**12


def shifted_prices(w):
    """Unshifted symmetric reference, with fixed-point enclosures and algebraic fallback."""
    x,y = sorted(w,reverse=True)
    def form(v):
        return ig.interval(ig.floor_scaled(v),ig.ceil_scaled(v))
    # Identical price branches to the auxiliary integrals. At a crossing,
    # recover the actual algebraic prices if the enclosure is wide.
    q = ig.menu(form(x),form(y),tables)
    if max(t.err+abs(t.x)+abs(t.y) for t in q)>ig.S*1e-8:
        return tuple(map(float,curve.menu(*map(sp.Rational,w))))
    a,b,p = (z.c/ig.S for z in q)
    return (a,b,p) if w[0]>=w[1] else (b,a,p)


def benchmark_rows(w):
    # The integration variables in the two rows have the same numerical values.
    # The first row faces buyer 2. The second faces the projected buyer 1.
    if max(w) <= F(1,2) and sum(w) <= prices.Q:
        a,b,p = 2/3,2/3,Q
    else:
        a,b,p = shifted_prices(w)
        a,p = a+float(C),p+float(C)
    other = shifted_prices((max(F(0),w[0]-C),w[1]))
    # Clipping above unit value leaves the payment integral unchanged.
    r1 = four_corner_revenue(min(a,1.),b,min(p,1.+b))
    return (a,b,p),r1+four_corner_revenue(*other)


def randomized_row(w):
    ops = compact_menu(mech.menu(w))
    cash = mass = probability = F(0)
    for opt in ops:
        ar = h_poly_area(h_clips(HOMOG_SQUARE,[h_guard(opt,z) for z in ops if z!=opt]))
        cash += opt[2]*ar
        mass += ar
        if any(0 < q < 1 for q in opt[:2]):
            probability += ar
    require(mass==1, 'invalid demand partition')
    return cash,probability


def sample(pair):
    i,h,l,weight = pair
    w = F(h,DEN),F(l,DEN)
    require(w[0]>w[1]>0 and w[0]<1,'grid vertex')
    row1,lot1 = randomized_row(w)
    row2,lot2 = randomized_row(w[::-1])
    require(row1==row2,'label symmetry of integrated payments')
    four = [o for o in mech.menu(w,optimized=False) if o[0] in (0,1) and o[1] in (0,1)]
    require(len(four)==4,'unexpected exit-only grid row')
    ref1,ref2 = benchmark_rows(w)[1],benchmark_rows(w[::-1])[1]
    return i,h,l,weight,float(row1+row2),float(2*menu_expected_revenue(four)),(ref1+ref2)/2,float((lot1+lot2)/2)


def cut_row(pair):
    j,n=pair
    w=F(2*j+1,320),F(n,5)
    options=mech.menu(w)
    corners={o[:2]:o[2] for o in options}
    posted=[float(corners[q]) for q in [(1,0),(0,1),(1,1)]] if len(options)>1 else None
    det=benchmark_rows(w)[0]
    return dict(w=list(map(str,w)),posted=posted,benchmark=det)


@lru_cache(None)
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def nodes(a,b,n):
    pts,weights=gauss(n)
    for t,k in zip(pts,weights):
        yield (a+b+(b-a)*float(t))/2, (b-a)*float(k)/2


def grid(order):
    for i,(a,b) in enumerate(zip(CUTS,CUTS[1:])):
        for x,wx in nodes(a,b,order):
            # Split at price thresholds and changes in the total-value floor.
            z=[float(v) for v in (prices.z_cut,prices.H,prices.d,.5,prices.theta,prices.t,
                                    prices.A,prices.C,curve.baseline.RADIUS)]
            z += [float(v)-x for v in (prices.Q,prices.p_star,prices.p_star+prices.tau)]
            cuts=sorted({0.,x}|{v for v in z if 0<v<x})
            for c,d in zip(cuts,cuts[1:]):
                for y,wy in nodes(c,d,order+int((d-c)*32)):
                    yield (i,round(x*DEN),round(y*DEN),2*wx*wy)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=12)
    parser.add_argument('--order',type=int,default=4)
    parser.add_argument('--output',type=Path,default=Path(__file__).with_name('sample.json'))
    args=parser.parse_args()
    if not 2<=args.order<=16 or args.workers<1:
        parser.error('Choose an order between 2 and 16 and a positive worker count.')
    global mech,tables
    mech=LotteryMenuMechanism()
    mech.menu((F('.86'),F('.42')))
    tables=ig.tables(8192)
    points=list(grid(args.order))
    print(len(points),'quadrature nodes on the sorted half',flush=True)
    with get_context('fork').Pool(args.workers) as pool:
        sections=pool.map(cut_row, [(j,n) for n in (1,3) for j in range(160)],chunksize=4)
        vals=list(pool.imap_unordered(sample,reversed(points),chunksize=8))
    vals.sort()
    result=dict(order=args.order,cuts=CUTS,denominator=DEN,
                columns=['bin','high','low','weight','randomized','corners','benchmark','fractional_probability'],
                slices=sections,nodes=vals)
    require(abs(sum(r[3] for r in vals)-1)<1e-10,'quadrature weights')
    args.output.write_text(json.dumps(result,separators=(',',':'))+'\n')


if __name__=='__main__':
    main()
