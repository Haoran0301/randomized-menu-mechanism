"""Monotone price curve, inverse reserve and 8,192-panel bound."""
from fractions import Fraction as F
from functools import lru_cache
import sympy as sp
import prices as M
import central as baseline
from radius import TRIAL


def marginal(z):
    return -z/2+3*z**2-9*z**3/4


def primitive(z):
    return -z**2/4+z**3-9*z**4/16


def height(l):
    return sp.Rational(1,2)+3*(M.e+l)**2/4


def source_cost(x, l):
    k = M.t-x
    w = 2*M.H*(x-M.theta)/(3*M.e*(M.d-M.H-k)+3*k**2/2)
    return TRIAL*(2*x-1)+3*M.e*l**2/2+l**3+2*(x-M.theta)*w+3*M.e*w**2/2


def algebraic_root(expr, var, lo, hi):
    polynomial = sp.Poly(sp.cancel(expr).as_numer_denom()[0],var,extension=True)
    physical = [v for v in polynomial.real_roots(radicals=False) if lo <= v <= hi]
    if len(physical) != 1:
        raise ArithmeticError("Expected a unique physical root on the specified interval")
    return physical[0]


@lru_cache(maxsize=256)
def frontier(x):
    l = sp.sqrt(4*(x-sp.Rational(1,2))/3)-M.e
    z = sp.Symbol("z")
    return algebraic_root((M.Q-x)*marginal(z)-source_cost(x,l),z,
                          sp.Rational(1,5),sp.Rational(41,200))


@lru_cache(maxsize=256)
def reserve(z):
    if (M.Q-M.theta)*marginal(z) <= source_cost(M.theta,0):
        return M.theta
    if (M.Q-baseline.X)*marginal(z) >= source_cost(baseline.X,M.tau):
        return baseline.X
    l = sp.Symbol("l")
    x = height(l)
    if sp.sympify(z).is_Rational:
        k = M.t-x
        denom = 3*M.e*(M.d-M.H-k)+3*k**2/2
        num = 2*M.H*(x-M.theta)
        fixed = TRIAL*(2*x-1)+3*M.e*l**2/2+l**3-(M.Q-x)*marginal(z)
        # Clear the positive denominator before taking the quadratic-field
        # norm. The physical branch is increasing and changes sign exactly once.
        polynomial = sp.Poly(fixed*denom**2+2*(x-M.theta)*num*denom+3*M.e*num**2/2,
                             l,extension=sp.sqrt(2))
        norm = polynomial.norm().sqf_part()
        for index,((left,right),_) in enumerate(norm.intervals(eps=sp.Rational(1,10**8))):
            left,right = max(left,0),min(right,M.tau)
            if left <= right and polynomial.eval(left) <= 0 <= polynomial.eval(right):
                return height(sp.CRootOf(norm,index))
        raise ArithmeticError("The exterior reserve has no physical isolated root")
    return height(algebraic_root(source_cost(x,l)-(M.Q-x)*marginal(z),l,0,M.tau))


def menu(x,y):
    high, low = max(x,y), min(x,y)
    if M.theta < high <= baseline.X and high+low <= M.Q:
        z = frontier(high)
        b = sp.Rational(1,2)+3*(M.A-z)**2/4
        return (M.A,b,z+b) if x > y else (b,M.A,z+b)
    a,b,p = baseline.menu(x,y)
    def raise_weak(z,price):
        if M.z_cut < z <= M.H and price < baseline.X:
            return max(price,reserve(z))
        return price
    aa,bb = raise_weak(x,a),raise_weak(y,b)
    return aa,bb,p+(aa-a)+(bb-b)


def outcome(own,opponent):
    a,b,p = menu(*opponent)
    x,y = own
    utilities = (0,x-a,y-b,x+y-p)
    idx = max(range(4),key=utilities.__getitem__)
    return ((0,0,0),(1,0,a),(0,1,b),(1,1,p))[idx]


def certificate(panels=8192):
    if panels < 1:
        raise ValueError("The number of integration panels must be positive")
    ref = baseline.certificate()
    lo0,hi0 = map(F,ref["revenue"])
    e,d,t,th,tau,h = map(F,(M.e,M.d,M.t,M.theta,M.tau,TRIAL))
    qlo,qhi = M.enclose(M.Q)
    hlo,hhi = M.enclose(M.H)
    lower_z,upper_z = M.enclose(M.z_cut)[1],hlo
    lower_root,upper_root = F(1,5),F(41,200)
    assert lower_z < lower_root < upper_root < upper_z
    assert sp.simplify(height(M.tau)-baseline.X) == 0
    assert M.enclose(M.Q-M.theta-sp.Rational(1,2))[1] < 0
    assert M.enclose(M.C+M.H-(M.A+M.d-M.D))[1] < 0
    assert M.enclose(M.d-M.H-M.D)[0] > 0 and e > M.D > 0
    assert M.enclose(3*M.e*(M.d-M.H-M.D)+3*M.D**2/2
                     -3*(baseline.X-M.theta)**2/2)[0] > 0
    assert M.enclose((M.Q-M.theta)*marginal(sp.Rational(1,5))-source_cost(M.theta,0))[1] < 0
    assert M.enclose((M.Q-baseline.X)*marginal(sp.Rational(41,200))
                     -source_cost(baseline.X,M.tau))[0] > 0
    w_end = 2*M.H*(baseline.X-M.theta)/(3*M.e*(M.d-M.H-M.t+baseline.X)
                                        +3*(M.t-baseline.X)**2/2)
    assert M.enclose(M.C-M.A-w_end)[0] > 0
    # Keep the quadrature sums on a common rational lattice.
    scale = 10**24
    rscale = 2**46
    def inverse_bound(target,upper):
        left = int(lower_root*rscale)
        right = int(upper_root*rscale)+1
        num,den = target.numerator,target.denominator
        while right-left > 1:
            m = (left+right)//2
            n = m*(-2*rscale**2+12*m*rscale-9*m*m)
            if n*den <= num*4*rscale**3:
                left = m
            else:
                right = m
        return F(right if upper else left,rscale)
    def value_bounds(l):
        x = F(1,2)+3*(e+l)**2/4
        k = t-x
        def loss(bound_h):
            denom = 3*e*(d-bound_h-k)+3*k*k/2
            assert denom > 0
            w = 2*bound_h*(x-th)/denom
            return h*(2*x-1)+3*e*l*l/2+l**3+2*(x-th)*w+3*e*w*w/2
        ll,lu = loss(hlo),loss(hhi)
        zl = inverse_bound(ll/(qhi-x),False)
        zu = inverse_bound(lu/(qlo-x),True)
        assert lower_z < zl <= zu < upper_z
        vl = (qlo-x)*(primitive(hlo)-primitive(zu))-(hhi-zl)*lu
        vu = (qhi-x)*(primitive(hhi)-primitive(zl))-(hlo-zu)*ll
        return x,F(vl*scale//1,scale),-F((-vu)*scale//1,scale)
    last_x,_,last_upper = value_bounds(F(0))
    gl,gu = F(0),F(0)
    for i in range(1,panels+1):
        x,lower,upper = value_bounds(tau*i/panels)
        gl += 4*(x-last_x)*lower
        gu += 4*(x-last_x)*last_upper
        last_x,last_upper = x,upper
    assert 0 < gl <= gu
    return M.enclosure_json(lo0+gl,hi0+gu)
