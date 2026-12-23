"""Enclose the two corrections to the base revenue and change the exterior threshold."""
from fractions import Fraction
import sympy as S
import prices as M
from prices import (params, z_cut, H, d, e, theta, t, A_low, A, C, r, p_star, tau, D, h,
                    enclose, enclosure_json)
from base_bounds import enclose_base


def corrected_bounds():
    assert 0 < params["z0"] < z_cut < H < d < S.Rational(1,2) < theta < t < A_low < A < C < r-e < r < 1
    assert p_star+tau-theta < d and 2*theta > p_star+tau
    assert p_star+tau < A+d-D and d-D > H
    assert t+S.Rational(1,2)-C > H and theta > H
    assert t+e > C and C+e < r
    k = (t+C)/2
    assert t < k < C and k+e < r
    base_lo, base_hi = enclose_base()
    lamb, z0 = params["lam"], params["z0"]
    weak_rev = theta*(1-theta)
    collar_gain = 4*h*((1-lamb)*(z0/4 + (H-z0)*weak_rev)
                       + (z_cut-z0)*(S.Rational(1,4)-weak_rev))
    strip_gain = 4*D*(H*tau**3 + 3*tau**4/8)
    cl, cu = enclose(collar_gain)
    sl, su = enclose(strip_gain)
    assert cl > 0 and sl > 0
    return enclosure_json(base_lo+cl+sl,base_hi+cu+su)


Q=S.Rational
TRIAL=Q(15250930,10**9)


def radius_polynomial():
    d,e,t,H,Z=M.d,M.e,M.t,M.H,M.z_cut
    h=S.Symbol("h",real=True)
    linear=(4*H*(t-Q(1,2))**2-Q(9,4)*(H-Z)*e**4-3*d**2*e**2+
            Q(3,2)*e**4-Q(8,3)*e**3+e**2)
    p=linear*h+e*(3*e-2)*h**2+e*(4-3*e)*h**3-3*e*h**4
    return h,p


def certificate():
    h,p=radius_polynomial()
    limit=1-M.t-2*M.e
    lo,hi=Q(15250929973,10**12),Q(15250929974,10**12)
    assert 0<lo<hi<=TRIAL<M.h<limit
    assert 1-M.h>M.C+M.e and 1-M.h-M.e>M.t+M.e
    # P''/e <= 6(4-3e)limit + 2(3e-2) on the admissible interval.
    assert 6*(4-3*M.e)*limit+2*(3*M.e-2)<0
    dp=S.diff(p,h)
    assert M.enclose(dp.subs(h,lo))[0]>0 and M.enclose(dp.subs(h,hi))[1]<0
    gl,gu=M.enclose(p.subs(h,TRIAL)-p.subs(h,M.h))
    assert gl>0
    rlo,rhi=map(Fraction,corrected_bounds())
    return M.enclosure_json(rlo+gl,rhi+gu)
