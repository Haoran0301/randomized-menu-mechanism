"""Coarse interval prices used when a rectangle crosses a branch boundary."""
from fractions import Fraction as F
import curve as reference

SCALE = 2**30


def box(value):
    a, b = reference.M.enclose(reference.sp.sympify(value))
    return int(F(a)*SCALE//1), int(-((-F(b)*SCALE)//1))


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def maximum(a, b):
    return max(a[0], b[0]), max(a[1], b[1])


def minimum(a, b):
    return min(a[0], b[0]), min(a[1], b[1])


def hull(rows):
    return min(r[0] for r in rows), max(r[1] for r in rows)


def square_cost(a):
    """Enclose three quarters of the square of an interval on the fixed-point lattice."""
    low = 0 if a[0] <= 0 <= a[1] else min(z*z for z in a)
    high = max(z*z for z in a)
    return 3*low//(4*SCALE), -((-3*high)//(4*SCALE))


M = reference.M
A, Q, D, E, T, C, H, THETA, AL, PS, TAU, Z, R, X, PRICE = map(box, (
    M.A, M.Q, M.d, M.e, M.t, M.C, M.H, M.theta, M.A_low, M.p_star, M.tau,
    M.z_cut, reference.baseline.RADIUS, reference.baseline.X, reference.baseline.PRICE))
ZERO, HALF, FIVESIX, CUTOFF = map(box, (0, F(1,2), F(5,6), F(1,3)))
WING = (0, sub(T, THETA)[1])
FRONTIER = (box(F(1,5))[0], box(F(41,200))[1])
SOURCE_WEAK = add(HALF, square_cost(sub(A, FRONTIER)))


def check_wing_range():
    # The root solves 2(E_s*z-F_s)+3(s-A)*z**2=0 and this expression
    # increases for z>=0. At both test values it is affine in s.
    for s in (M.A, M.C):
        e, f = M.root_terms(s)
        assert box(e)[0] > 0 and box(f)[0] >= 0
        assert box(2*(e*M.D-f)+3*(s-M.A)*M.D**2)[0] >= 0


def exterior(z):
    values = []
    if z[0] <= Z[1]:
        values.append(HALF)
    if z[1] >= Z[0] and z[0] <= H[1]:
        values.append(THETA)
    if z[1] >= H[0] and z[0] <= R[1]:
        values.append(minimum(R, add(maximum(D,z), E)))
    if z[1] >= R[0]:
        values.append(z)
    return hull(values)


def central(z, y, total):
    values = []
    if y[0] <= T[1]:
        possible = z[0] <= T[1] and y[1] >= THETA[0] and total[0] <= add(PS, TAU)[1]
        certain = z[1] < T[0] and y[0] > THETA[1] and total[1] < add(PS, TAU)[0]
        if possible:
            values.append(maximum(AL, sub(total, H)))
        if not certain:
            # guard inverts s+d-wing(s) on [A,C], with 0 <= wing <= t-theta.
            g = maximum(A, minimum(C, add(sub(total, D), WING)))
            lift = minimum(E, maximum(ZERO, sub(y, D)))
            values.append(maximum(maximum(A, add(z, lift)), minimum(C, minimum(add(z, E), g))))
    if y[1] >= T[0]:
        threshold = sub(PS, minimum(y, AL))
        eligible = z[0] <= threshold[1]
        ineligible = z[1] >= threshold[0]
        base = add(maximum(D,z), E)
        if y[0] <= A[1]:
            k = sub(y, E)
            opt = add(sub(FIVESIX, k), square_cost(k))
            if eligible:
                values.append(opt)
            if ineligible:
                values.append(maximum(base, opt))
        if y[1] >= A[0]:
            if eligible:
                values.append(sub(T, WING))
            if ineligible:
                values.append(base)
    return hull(values)


def weak_increment(z, price):
    if z[1] < Z[0] or z[0] > H[1] or price[0] >= X[1]:
        return ZERO
    upper = max(0, X[1]-price[0])
    lower = max(0, THETA[0]-price[1]) if z[0] > Z[1] and z[1] < H[0] else 0
    return lower, upper


def price_box(x, y):
    hi, lo, total = maximum(x, y), minimum(x, y), add(x,y)
    main, source = [], []
    def place(a,b,p,store):
        if x[1] >= y[0]:
            store.append((a,b,p))
        if y[1] >= x[0]:
            store.append((b,a,p))
    special = hi[1] >= THETA[0] and hi[0] <= X[1]
    interior_special = hi[0] > THETA[1] and hi[1] < X[0]
    if special and total[0] <= Q[1]:
        place(A, SOURCE_WEAK, add(FRONTIER, SOURCE_WEAK), source)
    if special and total[0] <= PS[1] and not (interior_special and total[1] < Q[0]):
        p = maximum(total, PRICE)
        place(A, sub(p, H), p, main)
    if not (interior_special and total[1] < PS[0]):
        if hi[1] >= R[0]:
            a, b = exterior(x), exterior(y)
            main.append((a,b,add(a,b)))
        if hi[1] >= C[0] and hi[0] <= R[1]:
            q, r = maximum(D,x), maximum(D,y)
            gx, gy = minimum(E, maximum(ZERO, sub(x,D))), minimum(E, maximum(ZERO, sub(y,D)))
            main.append((minimum(R,add(q,gy)), minimum(R,add(r,gx)), add(q,r)))
        if hi[0] <= C[1]:
            if lo[1] >= T[0]:
                main.append((add(x,E), add(y,E), total))
            if lo[0] <= T[1]:
                a, b = central(x,y,total), central(y,x,total)
                bound = []
                if hi[0] <= T[1]:
                    if hi[1] >= THETA[0]:
                        bound.append(maximum(total, PS))
                    if hi[0] <= THETA[1]:
                        bound.append(maximum(total, Q))
                if hi[1] >= T[0]:
                    if x[1] >= y[0]:
                        bound.append(add(sub(hi,E), b))
                    if y[1] >= x[0]:
                        bound.append(add(sub(hi,E), a))
                main.append((a,b,hull(bound)))
    for a,b,p in main:
        da, db = weak_increment(x,a), weak_increment(y,b)
        source.append((add(a,da), add(b,db), add(p,add(da,db))))
    return tuple(hull(axis) for axis in zip(*source))
