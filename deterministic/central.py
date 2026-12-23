"""Prices and integrated gain for the first central revision."""
from fractions import Fraction
import sympy as sp
import prices as M
from radius import TRIAL, certificate as radius_certificate


def bound(k):
    return sp.Rational(1, 2) + 3*max(0, M.A-k)**2/4


X = bound(M.A_low-M.e)
WEAK = bound(M.H)
PRICE = M.H+WEAK
RADIUS = 1-TRIAL


def menu(x, y):
    high, low = max(x, y), min(x, y)
    if M.theta < high <= X and high+low <= M.p_star:
        p = max(high+low, PRICE)
        return (M.A, p-M.H, p) if x > y else (p-M.H, M.A, p)
    return M.menu(x, y, radius=RADIUS)


def outcome(own, opponent):
    a, b, p = menu(*opponent)
    x, y = own
    utilities = (0, x-a, y-b, x+y-p)
    idx = max(range(4), key=utilities.__getitem__)
    return ((0,0,0), (1,0,a), (0,1,b), (1,1,p))[idx]


def certificate():
    d,e,t,A,Q,H = M.d,M.e,M.t,M.A,M.Q,M.H
    B = bound
    # Parameter checks for the central price region.
    signs = dict(
        floor_chain=min(M.z_cut, H-M.z_cut, d-H, sp.Rational(1,2)-d,
                        M.theta-sp.Rational(1,2), X-M.theta, t-X,
                        M.A_low-t, A-M.A_low, M.C-A, RADIUS-M.C-e, 1-RADIUS),
        bundle_floor_outer=M.C+d-Q,
        bundle_floor_large=2*t-Q,
        bundle_floor_mixed_low=sp.Rational(5,6)+3*d*d/4-Q,
        bundle_floor_mixed_high=A-e+M.theta-Q,
        both_large_singleton=t+e-A,
        eligible_coordinate=d-(M.p_star-t),
        eligible_weak_price=M.theta-(M.p_star-t+e),
        strong_low_coord=M.theta-e-M.z_cut,
        inverse_guard=d-M.D-M.z_cut,
        large_mixed_floor=A-e-M.z_cut,
        disjoint_weak_reductions=2*M.theta-M.p_star-M.tau,
        reduced_row_slack=M.A_low-B(H),
        revised_high_coordinate=PRICE-X,
        revised_weak_coordinate=d-(M.p_star-M.theta),
        revised_sources=B(H)-t,
        revised_bundle_over_Q=PRICE-Q,
        revised_discount=A-H,
    )
    margins = {}
    for key,value in signs.items():
        lo, hi = M.enclose(value)
        assert lo > 0, key
        margins[key] = M.enclosure_json(lo,hi)
    assert sp.simplify(B(M.z_cut)-A) == 0
    assert sp.simplify(B(A-e)-M.theta) == 0
    delta = M.A_low-WEAK
    gain = 4*(X-M.theta)*delta**2*(M.p_star-(X+M.theta)/2-delta/3)
    gl,gu = M.enclose(gain)
    assert gl > 0
    old = radius_certificate()
    pl,pu = map(Fraction,old)
    return dict(width=str(TRIAL), right_endpoint=M.enclosure_json(*M.enclose(X)),
                weak_reserve=M.enclosure_json(*M.enclose(WEAK)),
                revised_bundle_floor=M.enclosure_json(*M.enclose(PRICE)),
                strict_revenue_gain=M.enclosure_json(gl,gu),
                revenue=M.enclosure_json(pl+gl,pu+gu),
                row_inequality_margins=margins)
