"""Shared price constants, algebraic menu and enclosure utilities."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt
import sympy as S

params = {
    "u_rat": S.Rational("226504937/1000000000"),
    "d": S.Rational("1390836515456121907/4000000000000000000"),
    "e": S.Rational("47692309/250000000"),
    "h": S.Rational("7625473/500000000"),
    "eta": S.Rational("1981177/500000000"),
    "tau": S.Rational("8598977/1000000000"),
    "C": S.Rational("3623631/5000000"),
    "z0": S.Rational("39052429/200000000"),
    "lam": S.Rational("999999999/1000000000"),
}
d, e, h, eta, tau, C = (params[key] for key in ("d", "e", "h", "eta", "tau", "C"))
t = d + e
r = 1 - h
A = S.Rational(2, 3)
Q = (4 - S.sqrt(2)) / 3
p_star, A_low = Q + eta, A - tau
H = p_star - A_low
z_cut = Q - A
theta = S.Rational(1, 2) + 3*e**2/4
D = t - theta


def root_terms(s):
    w = s - A
    return 2*H - 3*e*w, 2*H*D + 3*e*(H-d)*w


@lru_cache(maxsize=256)
def wing_root(s):
    E, F = root_terms(s)
    return 2*F / (E + S.sqrt(E**2 + 6*(s-A)*F))


@lru_cache(maxsize=256)
def inverse_guard(total):
    if total <= A+d-D:
        return A
    if total >= C+d-wing_root(C):
        return C
    # T(s)=s+d-z_*(s) is strictly increasing. The physical root is
    # distinguished from the other quadratic branch by 0 <= z <= D.
    s = S.Symbol("s")
    z = s + d - total
    E, F = root_terms(s)
    polynomial = S.Poly(2*(F-E*z)-3*(s-A)*z**2, s, extension=True)
    roots = [v for v in polynomial.real_roots(radicals=False)
             if A <= v <= C and 0 <= v+d-total <= D]
    if len(roots) != 1:
        raise ArithmeticError("The physical inverse guard must have exactly one root")
    return roots[0]


def exterior_price(y, radius=r):
    if y <= z_cut:
        return S.Rational(1, 2)
    if y <= H:
        return theta
    if y >= radius:
        return y
    return min(radius, max(d, y) + e)


def menu(x, y, *, radius=r):
    """Return the two singleton prices and the bundle price for an opponent (x,y)."""
    if max(x, y) >= radius:
        a, b = exterior_price(x,radius), exterior_price(y,radius)
        return a, b, a+b
    q = lambda s: max(d, s)
    g = lambda s: min(e, max(0, s-d))
    total = x+y
    if max(x, y) > C:
        return min(radius, q(x)+g(y)), min(radius, q(y)+g(x)), q(x)+q(y)
    if min(x, y) > t:
        return x+e, y+e, total

    def single(own_coord, other_coord):
        if other_coord <= t:
            if own_coord <= t and other_coord > theta and total <= p_star+tau:
                return max(A_low, total-H)
            return max(A, own_coord+g(other_coord), min(C, own_coord+e, inverse_guard(total)))
        eligible = own_coord <= p_star - min(other_coord, A_low)
        if other_coord <= A:
            k = other_coord-e
            optimal = S.Rational(5,6)-k+3*k**2/4
            return optimal if eligible else max(q(own_coord)+e, optimal)
        return t-wing_root(other_coord) if eligible else q(own_coord)+e

    a, b = single(x, y), single(y, x)
    if max(x, y) <= t:
        return a, b, max(total, p_star if max(x,y)>theta else Q)
    return a, b, max(x,y)-e+(b if x>y else a)


def outcome(own, opponent, *, radius=r):
    a, b, p = menu(*opponent,radius=radius)
    x, y = own
    # First maximum is the outside option, then a singleton, then the bundle.
    utilities = (0, x-a, y-b, x+y-p)
    best = max(range(4), key=utilities.__getitem__)
    return ((0,0,0), (1,0,a), (0,1,b), (1,1,p))[best]


def enclose(expr):
    """Rational enclosure for an expression in Q(sqrt(2))."""
    J = S.sqrt(2)
    expr = S.expand(S.radsimp(expr))
    b = expr.coeff(J)
    a = expr - b*J
    assert a.is_Rational and b.is_Rational
    den = 10**55
    j = S.Rational(isqrt(2*den**2), den)
    endpoints = [Fraction(a+b*v) for v in (j, j+S.Rational(1,den))]
    return min(endpoints), max(endpoints)


def decimal_endpoint(number, upper=False, digits=24):
    scaled = number * 10**digits
    k = -((-scaled.numerator)//scaled.denominator) if upper else scaled.numerator//scaled.denominator
    whole, frac = divmod(k, 10**digits)
    return f"{whole}.{frac:0{digits}d}"


def enclosure_json(lo, hi):
    return [decimal_endpoint(lo), decimal_endpoint(hi, upper=True)]
