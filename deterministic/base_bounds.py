"""Recompute the base revenue integral and bound its wing approximation."""
from fractions import Fraction
from math import isqrt

import numpy as np
import sympy as S

from prices import d, e, h, eta, tau, C, params


def enclose_base():
    RAT = S.Rational
    J = S.sqrt(2)
    z0, lam = params['z0'], params['lam']
    rhoc = h
    r, A, Q = 1-h, RAT(2,3), (4-J)/3
    ps, AL = Q+eta, A-tau
    u_rat = params['u_rat']
    t = d+e
    assert t == RAT(1,2)+3*u_rat**2/4
    D = t - RAT(1, 2) - 3 * e**2 / 4
    theta2 = t - D
    k1 = A - u_rat
    s1, H, W = k1 + e, ps - AL, C - A
    Eb = lambda kv: RAT(5, 6) - kv + 3 * kv**2 / 4 - t

    den = 10**55
    j0 = RAT(isqrt(2 * den**2), den)
    j1 = j0 + RAT(1, den)
    assert j0**2 < 2 < j1**2

    def enc(q):
        q = S.expand(S.radsimp(S.cancel(q)))
        B1 = q.coeff(J)
        A1 = S.expand(q - B1 * J)
        assert A1.is_Rational and B1.is_Rational, f"Non-Q(sqrt2): {q}"
        return A1 + min(B1 * j0, B1 * j1), A1 + max(B1 * j0, B1 * j1)

    def pos(*qs):
        for idx, q in enumerate(qs):
            lo_q, _ = enc(q)
            assert lo_q > 0, f"Positivity #{idx} failed: float={float(lo_q):.3e}, expr={q}"

    def ordered(*qs):
        pos(*(b - a for a, b in zip(qs, qs[1:])))

    # Strict parameter inequalities used in the price regions.
    ordered(0, z0, Q - A, ps - A, H, d - D, d, RAT(1, 2), theta2, t, s1, AL, A, C, t + e, r - e, r, 1)
    ordered(t, Q, ps, ps + tau, A + d - D, A + d, 2 * t, 2 * AL)
    ordered(0, D, e)
    ordered(d, k1, A - e, A)
    pos(
        d - (ps + tau - (t - D)),
        2 * (t - D) - (ps + tau),
        A - D - t,
        t - (C - e),
        t + d - D - C,
        Q - (t + e),
        e - (A - t),
        AL - (ps + tau - d),
        C + e - t,
        r - C - e,
        theta2 - H,
        (d - D) - H,
        (2 * t - D - A) - H,
        theta2 - (ps - t),
        lam / 2 - (1 - t),
        lam * theta2 * (1 - theta2) - t * (1 - t),
        t - theta2 - (1 - lam) * (1 - theta2),
        Eb(d),
        e - Eb(d),
        1 - RAT(3, 2) * (A - d),
        A - s1 - D,
    )

    x, y, s, k, g, v, u, w, z = S.symbols("x y s k g v u w z")
    def it(f, var, lo, hi):
        return S.expand(sum(co * (hi ** (j + 1) - lo ** (j + 1)) / (j + 1) for (j,), co in S.Poly(f, var).terms()))

    qm = lambda n: (r ** (n + 1) + n * d ** (n + 1)) / (n + 1)
    cm = lambda n: t * d**n + ((r - e) ** (n + 1) - d ** (n + 1)) / (n + 1)
    qc2 = d**2 * (t**2 + d**2) / 2 + ((r - e) ** 4 - d**4) / 4 + e * ((r - e) ** 3 - d**3) / 3
    unc = 2 * r * qm(1) - r * qm(3) - 3 * qm(1) * qm(2) + 3 * r * qc2 + (3 * qm(1) - 2 * r) * cm(2) - 2 * r * cm(3)

    jv, nv = 3 * r - 2, r - t
    ic = nv * (r - e + d) / 2
    cap = jv * d * e**3 / 6 + (jv + 3 * d) * e**4 / 24 + e**5 / 40 + jv * ic * e**2 / 2 + (jv * nv + 3 * ic) * e**3 / 6 + nv * e**4 / 8
    prim = lambda z_v: z_v**2 / 2 - z_v**3 / 3
    jo = d * t * (1 - t) + prim(r) - prim(t) + e * r * (1 - r)
    ref = 2 * unc + 4 * cap + 4 * (h**2 / 2 - h**3 / 3 + h * jo)

    m1, m2, m3 = (t**2 + d**2) / 2, (t**3 + 2 * d**3) / 3, (t**4 + 3 * d**4) / 4
    old = (1 + 3 * d**2) * 2 * t * m1 - t * m3 - 3 * m2 * m1 - (2 * d**2 + 2 * d**3) * t**2
    M_s, N_s = 2 * t - Q, 2 * t - A - d
    f_mv = lambda v_s: -J * v_s**2 / 2 + v_s**3 / 2
    cen = t**2 * (12 + 2 * J) / 27 - J * M_s**4 / 24 + M_s**5 / 40 - d * N_s**4 / 4 - N_s**5 / 20

    X = A - t
    va = 2 * d**2 * X**3 - X**5 / 10
    fb = d * Eb(k) ** 2 + Eb(k) ** 3 / 3
    vb = 4 * it(fb, k, d, k1)
    fw1, fw2 = (ps - s) * Eb(s - e) ** 2, H * Eb(s - e) ** 2
    vw = 4 * (it(fw1, s, s1, AL) + it(fw2, s, AL, A))

    # Exact rational quadratic approximation za_quad(w) to z_*(w) on [0, W] + exact dglo >= 0 correction!
    E_w = 2 * H - 3 * e * w
    F_w = 2 * H * D + 3 * e * (H - d) * w
    pos(F_w.subs(w, W), E_w.subs(w, W), d - H - D, 2 * e * (d - H) - e**2)

    # Fit exact rational quadratic za_q(w) = c0 + c1*w + c2*w^2 in [0, D] across [0, W]!
    Hf, Df, ef, df, Wf = float(enc(H)[0]), float(D), float(e), float(d), float(W)
    wf_pts = np.array([0.0, 0.5 * Wf, Wf])
    Ea_f = 2.0 * Hf - 3.0 * ef * wf_pts
    Fa_f = 2.0 * Hf * Df + 3.0 * ef * (Hf - df) * wf_pts
    zs_pts = 2.0 * Fa_f / (Ea_f + np.sqrt(Ea_f**2 + 6.0 * wf_pts * Fa_f))
    # Round two proposed interpolation points. Bounds below are checked exactly.
    z_mid_r = RAT(int(round(zs_pts[1] * 10**9)), 10**9)
    z_end_r = RAT(max(1, int(round(zs_pts[2] * 10**9))), 10**9)
    # Lagrange polynomial at 0, W/2, W:
    u_n = w / W
    za_q = D * (1 - u_n) * (1 - 2 * u_n) + 4 * z_mid_r * u_n * (1 - u_n) + z_end_r * u_n * (2 * u_n - 1)
    # Prove 0 <= za_q(w) <= D on [0, W] by checking endpoints & vertex!
    pos(za_q.subs(w, 0), za_q.subs(w, W / 2), za_q.subs(w, W), D - za_q.subs(w, W / 2), D - za_q.subs(w, W))
    # Also check derivative at 0 is < 0 and quadratic coeff so za_q is monotone decreasing on [0, W]:
    dza_0 = S.diff(za_q, w).subs(w, 0)
    dza_W = S.diff(za_q, w).subs(w, W)
    pos(-dza_0, -dza_W)  # Since za_q is quadratic and za_q'(0)<0, za_q'(W)<0, za_q'<0 on ALL [0,W] -> 0 < z_end <= za_q <= D!!

    gain_expr = 2 * z * (D + 3 * e * w / 2) - z**2
    kloss_expr = e * d * z - e * z**2 / 2 + z**3 / 6
    G_expr = H * gain_expr - 3 * w * kloss_expr
    vg = 4 * it(S.expand(G_expr.subs(z, za_q)), w, 0, W)

    der = F_w - E_w * z - 3 * w * z**2 / 2
    isq = it(S.expand(der.subs(z, za_q) ** 2), w, 0, W)
    El = E_w.subs(w, W)
    dglo = 4 * isq * (El / 2) / (2 * H + 3 * W * D) ** 2

    lift = 4 * D * ((Q - t + D / 2) * f_mv(eta) - J * eta**3 / 3 + 3 * eta**4 / 8)
    jL = lambda p_s: 3 * (p_s - A) * tau**2 / 2 + tau**3
    strip = 4 * D * ((ps - t + D / 2 + tau) * jL(ps) + 3 * tau**4 / 4)

    collar1 = 4 * rhoc * z0 * (lam / 4 - t * (1 - t))
    collar2_H = 4 * rhoc * (H - z0) * (lam * theta2 * (1 - theta2) - t * (1 - t))

    tot_expr = S.expand(ref + 2 * (cen - old) + va + vb + vw + vg + lift - strip) + dglo + collar1 + collar2_H
    lo_cert, _ = enc(tot_expr)
    # Strong concavity bounds the true maximum above the quadratic trial
    # by its squared derivative divided by twice the curvature lower bound.
    _, hi_cert = enc(tot_expr - dglo + 2 * isq / El)
    return Fraction(lo_cert), Fraction(hi_cert)
