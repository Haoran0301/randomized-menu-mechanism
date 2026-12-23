"""Integer affine enclosures for the three integrals in the coordinate deduction test."""
import argparse
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from functools import lru_cache
from heapq import heappop, heappush
from itertools import count
import json
from math import sqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O. The integral checks use assertions.")

import curve as reference
import broad as coarse


S = 1 << 40


def floor_scaled(x):
    return int(F(x)*S//1)


def ceil_scaled(x):
    return -floor_scaled(-x)


class Form:
    """(c + x*xi + y*eta +/- error)/S, on normalized coordinates in [-1,1]."""
    __slots__ = ("c", "x", "y", "err", "lo", "hi")

    def __init__(self, c, x=0, y=0, err=0):
        self.c, self.x, self.y, self.err = c, x, y, err
        size = abs(x)+abs(y)+err
        self.lo, self.hi = c-size, c+size

    def __add__(self, b):
        return Form(self.c+b.c, self.x+b.x, self.y+b.y, self.err+b.err)

    def __sub__(self, b):
        if self is b:
            return ZERO
        return Form(self.c-b.c, self.x-b.x, self.y-b.y, self.err+b.err)

    def __mul__(self, b):
        c = self.c*b.c
        x, y = self.c*b.x+b.c*self.x, self.c*b.y+b.c*self.y
        err = (abs(self.c)*b.err+abs(b.c)*self.err+
               (self.hi-self.c)*(b.hi-b.c))
        # Each of the three coefficient divisions rounds down by less than one unit.
        return Form(c//S, x//S, y//S, -(-err//S)+(c%S!=0)+(x%S!=0)+(y%S!=0))


def interval(lo, hi):
    mid = (lo+hi)//2
    return Form(mid, err=hi-mid)


def variable(lo, hi, axis):
    mid = (lo+hi)//2
    # An odd endpoint sum costs at most one unit, for both the center and radius together.
    radius = (hi-lo)//2
    return Form(mid, radius if axis == 0 else 0, radius if axis == 1 else 0, (hi-lo)%2)


def constant(v):
    low, high = reference.M.enclose(reference.sp.sympify(v))
    return interval(floor_scaled(low), ceil_scaled(high))


M = reference.M
A, Q, D, E, T, C, H, TH, AL, PS, TAU, Z, R, X, PRICE = map(constant, (
    M.A, M.Q, M.d, M.e, M.t, M.C, M.H, M.theta, M.A_low, M.p_star,
    M.tau, M.z_cut, reference.baseline.RADIUS, reference.baseline.X, reference.baseline.PRICE))
ZERO, ONE, TWO, HALF, THREE4, THREE2, FIVE6 = map(constant, (0, 1, 2, F(1,2), F(3,4), F(3,2), F(5,6)))


def minimum(a, b):
    if a is b:
        return a
    diff = a-b
    if diff.hi <= 0:
        return a
    if diff.lo >= 0:
        return b
    return interval(min(a.lo,b.lo), min(a.hi,b.hi))


def maximum(a, b):
    if a is b:
        return a
    diff = a-b
    if diff.lo >= 0:
        return a
    if diff.hi <= 0:
        return b
    return interval(max(a.lo,b.lo), max(a.hi,b.hi))


class Crossing(Exception):
    pass


def le(a, b):
    diff = a-b
    if diff.hi <= 0:
        return True
    if diff.lo > 0:
        return False
    raise Crossing


@lru_cache(maxsize=16384)
def old_rectangle(xlo, xhi, ylo, yhi):
    unit = S//coarse.SCALE
    assert unit*coarse.SCALE == S
    box = lambda lo, hi: (max(0,lo//unit), min(coarse.SCALE,-(-hi//unit)))
    values = coarse.price_box(box(xlo,xhi), box(ylo,yhi))
    return tuple(interval(lo*unit, hi*unit) for lo, hi in values)


class Table:
    """Range of a clamped monotone function from certified samples on its graph."""
    def __init__(self, rows, increasing):
        self.xlo, self.xhi, self.ylo, self.yhi = map(list, zip(*rows))
        self.increasing = increasing
        assert all(x < y for x,y in zip(self.xhi, self.xlo[1:]))

    def __call__(self, x):
        i = max(0, bisect_right(self.xhi, x.lo)-1)
        j = min(len(self.xlo)-1, bisect_left(self.xlo, x.hi))
        if self.increasing:
            return interval(self.ylo[i], self.yhi[j])
        return interval(self.ylo[j], self.yhi[i])


def ratio(a, b):
    if b.lo <= 0:
        raise ArithmeticError("Derivative denominator must be positive")
    lower = min(a.lo*S//b.lo, a.lo*S//b.hi)
    upper = max(-(-a.hi*S//b.lo), -(-a.hi*S//b.hi))
    return interval(lower, upper)


def wing_derivative(s, k):
    numerator = THREE2*k*k-(TWO+ONE)*E*k+(TWO+ONE)*E*(D-H)
    denominator = (TWO+ONE)*(s-A)*k+TWO*H-(TWO+ONE)*E*(s-A)
    return ratio(ZERO-numerator, denominator)


def with_derivative(table, x, derivative):
    direct = table(x)
    if x.hi <= table.xlo[0] or x.lo >= table.xhi[-1] or direct.err <= 4:
        return direct
    bounds = derivative(direct)
    if x.lo <= table.xhi[0] or x.hi >= table.xlo[-1]:
        bounds = interval(min(0,bounds.lo),max(0,bounds.hi))
    center = Form(x.c)
    result = table(center)+Form(bounds.c)*(x-center)
    extra = -(-(bounds.err*(x.hi-x.c))//S)
    affine = Form(result.c,result.x,result.y,result.err+extra)
    return affine if affine.err < direct.err else direct


def root_interval(guess, signs):
    mid = round(guess*S)
    for radius in (8, 64, 512, 4096, 32768):
        lo, hi = mid-radius, mid+radius
        if signs(F(lo,S))[1] < 0 and signs(F(hi,S))[0] > 0:
            return lo, hi
    raise ArithmeticError("Root proposal failed its exact sign checks")


@lru_cache(maxsize=2)
def tables(n):
    a,c,t,d,e,theta,tau = map(F, (M.A,M.C,M.t,M.d,M.e,M.theta,M.tau))
    hlo,hhi=M.enclose(M.H)
    qlo,qhi=M.enclose(M.Q)
    wing_rows, guard_rows, frontier_rows, reserve_rows = [],[],[],[]
    for i in range(n+1):
        s=a+(c-a)*i/n
        v=s-a
        base=2*float(hlo)-3*float(e*v)
        target=2*float(hlo*(t-theta))+3*float(e*(hlo-d)*v)
        guess=2*target/(base+sqrt(base**2+6*float(v)*target))
        def wing_sign(k):
            terms=[3*v*k*k/2+(2*h-3*e*v)*k-2*h*(t-theta)-3*e*(h-d)*v for h in (hlo,hhi)]
            return min(terms),max(terms)
        wlo,whi=root_interval(guess,wing_sign)
        slo,shi=floor_scaled(s),ceil_scaled(s)
        wing_rows.append((slo,shi,wlo,whi))
        guard_rows.append((floor_scaled(s+d)-whi,ceil_scaled(s+d)-wlo,slo,shi))

        l=tau*i/n
        x=F(1,2)+3*(e+l)**2/4
        k=t-x
        def cost(h):
            den=3*e*(d-h-k)+3*k*k/2
            assert den>0
            w=2*h*(x-theta)/den
            return F(reference.TRIAL)*(2*x-1)+3*e*l*l/2+l**3+2*(x-theta)*w+3*e*w*w/2
        low,high=cost(hlo)/(qhi-x),cost(hhi)/(qlo-x)
        assert 0 < low <= high
        left,right=.2,.205
        for _ in range(39):
            mid=(left+right)/2
            if reference.marginal(mid)<float(low):
                left=mid
            else:
                right=mid
        def frontier_sign(value):
            m=reference.marginal(value)
            return m-high,m-low
        zlo,zhi=root_interval((left+right)/2,frontier_sign)
        xlo,xhi=floor_scaled(x),ceil_scaled(x)
        frontier_rows.append((xlo,xhi,zlo,zhi))
        reserve_rows.append((zlo,zhi,xlo,xhi))
    return Table(wing_rows,False),Table(guard_rows,True),Table(frontier_rows,True),Table(reserve_rows,True)


def menu(x, y, roots, range_only=False):
    wing_table, guard_table, frontier, reserve = roots
    def wing(v):
        if range_only:
            return wing_table(v)
        return with_derivative(wing_table,v,lambda k:wing_derivative(v,k))
    def guard(v):
        if range_only:
            return guard_table(v)
        def derivative(s):
            return ratio(ONE,ONE-wing_derivative(s,wing_table(s)))
        return with_derivative(guard_table,v,derivative)
    hi,lo=maximum(x,y),minimum(x,y)
    total=x+y
    def exterior(v):
        if le(v,Z):
            return HALF
        if le(v,H):
            return TH
        return minimum(R,maximum(D,v)+E) if le(v,R) else v

    def central(z,v):
        if le(v,T):
            if le(z,T) and not le(v,TH) and le(total,PS+TAU):
                return maximum(AL,total-H)
            return maximum(maximum(A,z+minimum(E,maximum(ZERO,v-D))),
                           minimum(minimum(C,z+E),guard(total)))
        k=v-E
        trial=FIVE6-k+THREE4*k*k if le(v,A) else T-wing(v)
        if le(z,PS-minimum(v,AL)):
            return trial
        return maximum(maximum(D,z)+E,trial) if le(v,A) else maximum(D,z)+E

    try:
        if not le(hi,TH) and le(hi,X) and le(total,PS):
            if le(total,Q):
                z=frontier(hi)
                weak=HALF+THREE4*(A-z)*(A-z)
                return A,weak,z+weak
            p=maximum(total,PRICE)
            a,b=A,p-H
        elif le(R,hi):
            a,b=exterior(hi),exterior(lo)
            p=a+b
        elif not le(hi,C):
            q,j=maximum(D,hi),maximum(D,lo)
            a=minimum(R,q+minimum(E,maximum(ZERO,lo-D)))
            b=minimum(R,j+minimum(E,maximum(ZERO,hi-D)))
            p=q+j
        elif not le(lo,T):
            a,b,p=hi+E,lo+E,total
        else:
            a,b=central(hi,lo),central(lo,hi)
            p=maximum(total,PS if not le(hi,TH) else Q) if le(hi,T) else hi-E+b
        def corrected(v,price):
            if not le(v,Z) and le(v,H):
                return maximum(price,reserve(v))
            return price
        aa,bb=corrected(hi,a),corrected(lo,b)
        return aa,bb,p+(aa-a)+(bb-b)
    except Crossing:
        # Both requested functionals are invariant under exchanging the singleton prices.
        return old_rectangle(x.lo,x.hi,y.lo,y.hi)


def functional(values, edge):
    a,b,p=values
    discount=a+b-p
    if not edge:
        return ONE-p+discount*(ONE-THREE2*p)
    return (a*(ONE-a)*(p-a)+b*(ONE-b)*(p-b)+
            p*((ONE-p+a)*(ONE-p+b)-HALF*discount*discount))


def integrate(mode, tolerance, roots, range_only=False):
    if mode not in ("row_integral", "lower_edge_revenue", "upper_edge_revenue", "reference_row"):
        raise ValueError(mode)
    edge = mode in ("lower_edge_revenue", "upper_edge_revenue")
    cuts=(D,E,T,C,H,TH,AL,Z,R,X,A)
    points=sorted({0,S,*[k for x in cuts for k in (x.lo-8,x.hi+8)]})
    queue=[]
    counter=count()
    low_sum=high_sum=evaluations=0
    def push(x0,x1,y0,y1,weight):
        nonlocal low_sum,high_sum,evaluations
        xx=variable(x0,x1,0)
        yy=variable(y0,y1,1)
        f=functional(menu(xx,yy,roots,range_only),mode != "row_integral")
        volume=(y1-y0)*(S if edge else x1-x0)*weight
        lo,hi=(f.c-f.err)*volume,(f.c+f.err)*volume
        low_sum+=lo
        high_sum+=hi
        heappush(queue, (lo-hi,next(counter),lo,hi,x0,x1,y0,y1,weight))
        evaluations+=1
    for i,(x0,x1) in enumerate(zip(points,points[1:])):
        if edge:
            end=0 if mode=="lower_edge_revenue" else S
            push(end,end,x0,x1,1)
        else:
            for j in range(i+1):
                push(x0,x1,points[j],points[j+1],1 if i==j else 2)
    target=int(tolerance*S**3)
    while high_sum-low_sum>target:
        _,_,lo,hi,x0,x1,y0,y1,weight=heappop(queue)
        low_sum-=lo
        high_sum-=hi
        if x1-x0>y1-y0:
            mid=(x0+x1)//2
            if mid==x0:
                raise ArithmeticError("Exhausted fixed point precision")
            push(x0,mid,y0,y1,weight)
            push(mid,x1,y0,y1,weight)
        else:
            mid=(y0+y1)//2
            if mid==y0:
                raise ArithmeticError("Exhausted fixed point precision")
            push(x0,x1,y0,mid,weight)
            push(x0,x1,mid,y1,weight)
    return [str(F(low_sum,S**3)),str(F(high_sum,S**3))],evaluations


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels",type=int,default=8192)
    parser.add_argument("--width",type=F,default=F(1,250000))
    parser.add_argument("--range-only",action="store_true",
                        help="Use just monotone graph ranges for both the wing and its inverse")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.width<=0 or args.panels<2:
        parser.error("Use a positive width and at least two graph panels")
    coarse.check_wing_range()
    roots=tables(args.panels)
    results=dict(integrand_version=1,panels=args.panels,width=str(args.width),evaluations={})
    for key in ("lower_edge_revenue","upper_edge_revenue","row_integral"):
        result,n=integrate(key,args.width,roots,args.range_only)
        print(key, [float(F(x)) for x in result], n, flush=True)
        results[key]=result
        results["evaluations"][key]=n
    if args.output:
        args.output.write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()
