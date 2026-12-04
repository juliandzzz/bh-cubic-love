"""Exact perturbative 3D Einstein-Ernst solver up to cubic order."""

from __future__ import annotations

from fractions import Fraction

import symrs as sr

from ernst_perturb import (
    ONE,
    ZERO,
    CMode,
    T_poly,
    U,
    X,
    _clean,
    cm_real,
    cm_zero,
    project_u,
    unnorm_Y,
)

Key = tuple[int, ...]


def subkeys_of(target: Key) -> list[Key]:
    """Return all keys <= target componentwise, sorted by total degree."""
    keys: list[Key] = [()]
    for cap in target:
        keys = [k + (i,) for k in keys for i in range(cap + 1)]
    keys.sort(key=lambda k: (sum(k), k))
    return keys


def key_add(a: Key, b: Key) -> Key:
    return tuple(x + y for x, y in zip(a, b))


def key_sub(a: Key, b: Key) -> Key:
    return tuple(x - y for x, y in zip(a, b))


def key_le(a: Key, b: Key) -> bool:
    return all(x <= y for x, y in zip(a, b))


class PSeries:
    """Truncated multivariate perturbation series whose coefficients are CMode objects."""

    def __init__(self, target: Key, data: dict[Key, CMode] | None = None):
        self.target = target
        self.zkey = (0,) * len(target)
        self.data: dict[Key, CMode] = {}
        if data:
            for k, v in data.items():
                if key_le(k, target) and not v.is_zero():
                    self.data[k] = v

    @classmethod
    def const(cls, target: Key, expr: sr.Expr, m: int = 0) -> PSeries:
        zkey = (0,) * len(target)
        return cls(target, {zkey: cm_real(expr, m)})

    def get(self, k: Key) -> CMode:
        return self.data.get(k, cm_zero(0))

    def __neg__(self) -> PSeries:
        return PSeries(self.target, {k: -v for k, v in self.data.items()})

    def scale(self, c: sr.Expr | int | Fraction) -> PSeries:
        if c == 0:
            return PSeries(self.target)
        return PSeries(self.target, {k: v.scale(c) for k, v in self.data.items()})

    def add(self, other: PSeries) -> PSeries:
        out = dict(self.data)
        for k, v in other.data.items():
            if k in out:
                s = out[k].add(v)
                if s.is_zero():
                    del out[k]
                else:
                    out[k] = s
            else:
                out[k] = v
        return PSeries(self.target, out)

    def sub(self, other: PSeries) -> PSeries:
        return self.add(-other)

    def mul(self, other: PSeries) -> PSeries:
        out: dict[Key, CMode] = {}
        for ka, va in self.data.items():
            for kb, vb in other.data.items():
                kc = key_add(ka, kb)
                if not key_le(kc, self.target):
                    continue
                prod = va.mul(vb)
                if prod.is_zero():
                    continue
                if kc in out:
                    s = out[kc].add(prod)
                    if s.is_zero():
                        del out[kc]
                    else:
                        out[kc] = s
                else:
                    out[kc] = prod
        return PSeries(self.target, out)

    def inv(self) -> PSeries:
        """Exact series inverse assuming leading (0,...,0) term is a nonzero real m=0 rational function."""
        f0 = self.data.get(self.zkey)
        assert f0 is not None and f0.m == 0 and f0.im == ZERO and f0.re != ZERO
        inv0 = _clean(ONE / f0.re)
        # delta = -inv0 * (self - f0)
        delta_data = {k: v.scale(-inv0) for k, v in self.data.items() if k != self.zkey}
        delta = PSeries(self.target, delta_data)
        max_deg = sum(self.target)
        # 1 + delta + delta^2 + ... + delta^max_deg
        acc = PSeries.const(self.target, ONE)
        cur = PSeries.const(self.target, ONE)
        for _ in range(max_deg):
            cur = cur.mul(delta)
            if not cur.data:
                break
            acc = acc.add(cur)
        return acc.scale(inv0)

    def dx(self) -> PSeries:
        return PSeries(self.target, {k: v.dx() for k, v in self.data.items()})

    def du(self) -> PSeries:
        return PSeries(self.target, {k: v.du() for k, v in self.data.items()})

    def dp(self) -> PSeries:
        return PSeries(self.target, {k: v.dp() for k, v in self.data.items()})

    def deriv(self, i: int) -> PSeries:
        if i == 0:
            return self.dx()
        if i == 1:
            return self.du()
        return self.dp()


def compute_field_equations(
    target: Key,
    phi_pert: PSeries,
    beta_pert: PSeries,
    H2: PSeries,
    K: PSeries,
    h1: PSeries,
) -> dict[str, PSeries]:
    """Evaluate exact projected field equations up to target key.

    Returns PSeries for:
      G_phi, G_beta, G_xx, G_xA_div, G_xA_curl, G_tr, G_tf, G_tfa
    """
    z = PSeries(target)
    one = PSeries.const(target, ONE)
    x2m1 = PSeries.const(target, X**2 - ONE)
    u2m1 = PSeries.const(target, ONE - U**2)
    inv_u2m1 = PSeries.const(target, ONE / (ONE - U**2))

    # Metric components gamma_{ij} in (x=0, u=1, phi=2)
    g00 = one.add(H2)
    g11 = x2m1.mul(inv_u2m1).mul(one.add(K))
    g22 = x2m1.mul(u2m1).mul(one.add(K))
    g01 = inv_u2m1.mul(h1.dp())
    g02 = u2m1.mul(h1.du()).scale(-1)
    g12 = z
    g = [[g00, g01, g02], [g01, g11, g12], [g02, g12, g22]]

    # Exact 3x3 inverse via cofactors / det
    c00 = g11.mul(g22).sub(g12.mul(g12))
    c01 = g02.mul(g12).sub(g01.mul(g22))
    c02 = g01.mul(g12).sub(g02.mul(g11))
    c11 = g00.mul(g22).sub(g02.mul(g02))
    c12 = g01.mul(g02).sub(g00.mul(g12))
    c22 = g00.mul(g11).sub(g01.mul(g01))
    det = g00.mul(c00).add(g01.mul(c01)).add(g02.mul(c02))
    inv_det = det.inv()
    ginv = [
        [c00.mul(inv_det), c01.mul(inv_det), c02.mul(inv_det)],
        [c01.mul(inv_det), c11.mul(inv_det), c12.mul(inv_det)],
        [c02.mul(inv_det), c12.mul(inv_det), c22.mul(inv_det)],
    ]

    # Derivatives dg[k][i][j] = d_k g_{ij}
    dg = [[[g[i][j].deriv(k) for j in range(3)] for i in range(3)] for k in range(3)]

    # Christoffel symbols Gamma[k][i][j] (symmetric in i, j)
    Gamma: list[list[list[PSeries]]] = [[[z for _ in range(3)] for _ in range(3)] for _ in range(3)]
    half = Fraction(1, 2)
    for k in range(3):
        for i in range(3):
            for j in range(i, 3):
                acc = z
                for l in range(3):
                    term = dg[i][j][l].add(dg[j][i][l]).sub(dg[l][i][j])
                    acc = acc.add(ginv[k][l].mul(term))
                val = acc.scale(half)
                Gamma[k][i][j] = val
                Gamma[k][j][i] = val

    # Trace Gamma_trace[i] = sum_k Gamma^k_{ki}
    Gtr = [Gamma[0][0][i].add(Gamma[1][1][i]).add(Gamma[2][2][i]) for i in range(3)]

    # Ricci tensor R_{ij} = d_k Gamma^k_{ij} - d_j Gtr_i + Gtr_l Gamma^l_{ij} - Gamma^k_{jl} Gamma^l_{ik}
    R = [[z for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            acc = z
            for k in range(3):
                acc = acc.add(Gamma[k][i][j].deriv(k))
            acc = acc.sub(Gtr[i].deriv(j))
            for l in range(3):
                acc = acc.add(Gtr[l].mul(Gamma[l][i][j]))
                for k in range(3):
                    acc = acc.sub(Gamma[k][j][l].mul(Gamma[l][i][k]))
            R[i][j] = acc
            R[j][i] = acc

    # Scalar gradients: d_i phi (including background bar_phi' = 1/(x^2-1)) and d_i beta
    dphi = [
        PSeries.const(target, ONE / (X**2 - ONE)).add(phi_pert.dx()),
        phi_pert.du(),
        phi_pert.dp(),
    ]
    dbeta = [beta_pert.dx(), beta_pert.du(), beta_pert.dp()]

    # Helper for Laplacian Delta_gamma f given df = [d_0 f, d_1 f, d_2 f]
    def laplacian(df: list[PSeries]) -> PSeries:
        acc = z
        for i in range(3):
            for j in range(3):
                hess = df[i].deriv(j)
                for k in range(3):
                    hess = hess.sub(Gamma[k][i][j].mul(df[k]))
                acc = acc.add(ginv[i][j].mul(hess))
        return acc

    def inner(v1: list[PSeries], v2: list[PSeries]) -> PSeries:
        acc = z
        for i in range(3):
            for j in range(3):
                acc = acc.add(ginv[i][j].mul(v1[i]).mul(v2[j]))
        return acc

    # Exact hyperbolic expansions through cubic order (valid through O(beta^3)):
    #   cosh^2(2*beta) = 1 + 4*beta^2
    #   tanh(2*beta)   = 2*beta - (8/3)*beta^3
    #   sinh(4*beta)   = 4*beta + (32/3)*beta^3
    b2 = beta_pert.mul(beta_pert)
    b3 = b2.mul(beta_pert)
    cosh2_2b = one.add(b2.scale(4))
    tanh_2b = beta_pert.scale(2).sub(b3.scale(Fraction(8, 3)))
    sinh_4b = beta_pert.scale(4).add(b3.scale(Fraction(32, 3)))

    G_phi = laplacian(dphi).add(tanh_2b.mul(inner(dbeta, dphi)).scale(4))
    G_beta = laplacian(dbeta).sub(sinh_4b.mul(inner(dphi, dphi)))

    G = [[z for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            s_ij = cosh2_2b.mul(dphi[i]).mul(dphi[j]).scale(2).add(dbeta[i].mul(dbeta[j]).scale(2))
            G[i][j] = R[i][j].sub(s_ij)
            G[j][i] = G[i][j]

    # Angular projections on unit 2-sphere (u, phi):
    def sphere_div(Vu: PSeries, Vp: PSeries) -> PSeries:
        return u2m1.mul(Vu).du().add(inv_u2m1.mul(Vp.dp()))

    def sphere_curl(Vu: PSeries, Vp: PSeries) -> PSeries:
        return Vu.dp().sub(Vp.du())

    def sphere_lap(f: PSeries) -> PSeries:
        return u2m1.mul(f.du()).du().add(inv_u2m1.mul(f.dp().dp()))

    G_xA_div = sphere_div(G[0][1], G[0][2])
    G_xA_curl = sphere_curl(G[0][1], G[0][2])
    G_tr = u2m1.mul(G[1][1]).add(inv_u2m1.mul(G[2][2]))

    # W_A = D^B G_{BA}
    u_s = PSeries.const(target, U)
    inv_u2m1_sq = PSeries.const(target, ONE / (ONE - U**2)**2)
    Wu = (
        u2m1.mul(G[1][1]).du()
        .add(inv_u2m1.mul(G[1][2].dp()))
        .sub(u_s.mul(G[1][1]))
        .add(u_s.mul(inv_u2m1_sq).mul(G[2][2]))
    )
    Wp = u2m1.mul(G[1][2]).du().add(inv_u2m1.mul(G[2][2].dp()))

    G_tf = sphere_div(Wu, Wp).sub(sphere_lap(G_tr).scale(half))
    G_tfa = sphere_curl(Wu, Wp)

    return {
        'G_phi': G_phi,
        'G_beta': G_beta,
        'G_xx': G[0][0],
        'G_xA_div': G_xA_div,
        'G_xA_curl': G_xA_curl,
        'G_tr': G_tr,
        'G_tf': G_tf,
        'G_tfa': G_tfa,
    }


def solve_L_poly(l: int, S_x: sr.Expr) -> sr.Expr:
    """Solve L_l y = ((x^2-1) y')' - (l(l+1) + 4/(x^2-1)) y = S_x for the unique covariant polynomial y(x)
    with zero T_l component (valid when S_x is a polynomial of opposite parity to T_l, i.e., quadratic order).

    Uses exact orthogonal expansion in T_n(x) on [-1, 1], since L_l T_n = (n(n+1) - l(l+1)) T_n!
    """
    S_x = _clean(S_x)
    if S_x == ZERO:
        return ZERO
    L = l * (l + 1)
    # Determine max degree in x from polynomial expansion
    S_exp = sr.expand(S_x)
    # Estimate upper bound on n by testing degrees up to 24 (more than enough for l<=6)
    # Better: find exact degree of S_exp in x via polynomial conversion
    max_n = _poly_deg_x(S_exp)
    # Verify S_x is orthogonal to T_l (zero quadratic obstruction!)
    if l >= 2:
        obstr = _clean(sr.integrate(T_poly(l) * S_exp, (X, -ONE, ONE)))
        assert obstr == ZERO, f'Nonzero obstruction at l={l}: {obstr}'
    # Expand y = sum_{n=2}^{max_n} c_n T_n(x) with n != l
    y = ZERO
    for n in range(2, max_n + 1):
        if n == l:
            continue
        Tn = T_poly(n)
        num = _clean(sr.integrate(Tn * S_exp, (X, -ONE, ONE)))
        if num == ZERO:
            continue
        den = _clean(sr.integrate(Tn * Tn, (X, -ONE, ONE)))
        c_n = _clean(num / (den * (n * (n + 1) - L)))
        y = sr.expand(y + c_n * Tn)
    # Verify exact ODE residual == 0!
    res = _clean(sr.diff((X**2 - ONE) * sr.diff(y, X), X) - (L + 4 / (X**2 - ONE)) * y - S_exp)
    assert res == ZERO, f'solve_L_poly failed at l={l}: residual={res}'
    return y


def _poly_deg_x(expr: sr.Expr) -> int:
    """Return degree of a polynomial expression in X."""
    return sr.expand(expr).to_polynomial([X]).degree()


def solve_polar_l0(Sig_Delta: sr.Expr, Sig_xx: sr.Expr, Sig_tr: sr.Expr, odd_phi: bool) -> tuple[sr.Expr, sr.Expr, sr.Expr]:
    """Solve quadratic l=0 polar equations with K=0, covariant polynomial (phi, H2).

    Equations (App. A of 2612.04246):
      ((x^2-1) phi')' - (1/2) H2' + (x^2-1) Sig_Delta = 0
      x H2' - 4 phi' + (x^2-1) Sig_xx = 0
      x H2' + 2 H2 + Sig_tr = 0
    Notice the 3rd equation is (x^2 H2)' = -x Sig_tr -> uniquely determines polynomial H2!
    Then the 2nd equation gives 4 phi' = x H2' + (x^2-1) Sig_xx -> uniquely determines polynomial phi up to const!
    Covariance (odd_phi=True when parity of phi is odd) sets const = 0!
    """
    rhs_H2 = sr.expand(-X * _clean(Sig_tr))
    int_H2 = sr.expand(sr.integrate(rhs_H2, X))
    H2 = _clean(int_H2 / X**2)
    dphi = _clean((X * sr.diff(H2, X) + (X**2 - ONE) * _clean(Sig_xx)) * sr.rational(1, 4))
    phi = sr.expand(sr.integrate(dphi, X))
    # If odd_phi, constant term is already 0 from indefinite integral; verify 1st eq!
    res1 = _clean(sr.diff((X**2 - ONE) * sr.diff(phi, X), X) - sr.rational(1, 2) * sr.diff(H2, X) + (X**2 - ONE) * _clean(Sig_Delta))
    assert res1 == ZERO, f'l=0 Delta check failed: {res1}'
    res3 = _clean(X * sr.diff(H2, X) + 2 * H2 + _clean(Sig_tr))
    assert res3 == ZERO, f'l=0 tr check failed: {res3}'
    return (phi, H2, ZERO)


def solve_polar_l1(Sig_Delta: sr.Expr, Sig_xA: sr.Expr, Sig_tr: sr.Expr, Sig_xx: sr.Expr) -> tuple[sr.Expr, sr.Expr, sr.Expr]:
    """Solve quadratic l=1 polar equations with K=0, covariant polynomial (phi, H2).

    Equations (App. A of 2612.04246):
      x H2' + 3 H2 + Sig_tr = 0   => (x^3 H2)' = -x^2 Sig_tr => unique polynomial H2!
      -x H2 + 4 phi + (x^2-1) Sig_xA = 0 => unique phi!
    """
    rhs_H2 = sr.expand(-X**2 * _clean(Sig_tr))
    H2 = _clean(sr.integrate(rhs_H2, X) / X**3)
    phi = _clean((X * H2 - (X**2 - ONE) * _clean(Sig_xA)) * sr.rational(1, 4))
    # Verify Delta and xx checks!
    res1 = _clean(sr.diff((X**2 - ONE) * sr.diff(phi, X), X) - 2 * phi - sr.rational(1, 2) * sr.diff(H2, X) + (X**2 - ONE) * _clean(Sig_Delta))
    assert res1 == ZERO, f'l=1 Delta check failed: {res1}'
    res_xx = _clean(X * sr.diff(H2, X) + H2 - 4 * sr.diff(phi, X) + (X**2 - ONE) * _clean(Sig_xx))
    assert res_xx == ZERO, f'l=1 xx check failed: {res_xx}'
    return (phi, H2, ZERO)


def solve_beta_l0_or_l1(l: int, S_x: sr.Expr) -> sr.Expr:
    """Solve L_l beta = ((x^2-1) beta')' - (L + 4/(x^2-1)) beta = S_x for l=0 or l=1."""
    S_x = _clean(S_x)
    if S_x == ZERO:
        return ZERO
    L = l * (l + 1)
    S_mul = sr.expand(_clean((X**2 - ONE) * S_x))
    deg = _poly_deg_x(S_mul)
    cs = [sr.Symbol(f'c_{k}') for k in range(deg + 1)]
    beta = sum(cs[k] * X**k for k in range(deg + 1))
    lhs = sr.expand((X**2 - ONE)**2 * sr.diff(beta, X, 2) + 2 * X * (X**2 - ONE) * sr.diff(beta, X) - (L * (X**2 - ONE) + 4) * beta)
    diff_e = sr.expand(lhs - S_mul)
    max_k = diff_e.to_polynomial([X]).degree()
    eqs = [c for k in range(max_k + 1) if (c := sr.expand(diff_e.coeff(X, k))) != ZERO]
    sols = sr.linsolve(eqs, cs)
    assert sols, f'No polynomial solution for beta at l={l}! S_x = {S_x}'
    sol = sols[0]
    beta_sol = sr.expand(beta.subs(sol))
    res = _clean(sr.diff((X**2 - ONE) * sr.diff(beta_sol, X), X) - (L + 4 / (X**2 - ONE)) * beta_sol - S_x)
    assert res == ZERO, f'solve_beta_l0_or_l1 residual nonzero at l={l}: {res}'
    return beta_sol


def linear_K_from_T(l: int) -> sr.Expr:
    """Linear K^{(1)}_l for phi^{(1)}_l = T_l(x): (x^2-1) K' = -4 T_l, (L-2) K = 4x K' + (x^2-1) K''."""
    L = l * (l + 1)
    T = T_poly(l)
    Kp = _clean(-4 * T / (X**2 - ONE))
    K = _clean((4 * X * Kp + (X**2 - ONE) * sr.diff(Kp, X)) / (L - 2))
    return sr.expand(K)


def solve_order_n_key(
    key: Key,
    eqs: dict[str, PSeries],
    l_max: int,
) -> tuple[CMode, CMode, CMode, CMode, CMode]:
    """Given field equations evaluated with order-n fields at `key` set to zero,
    solve for (phi, beta, H2, K, h1) at `key` (assuming quadratic order: covariant polynomials).
    """
    # Determine m for this key from any nonzero equation component
    m = 0
    for v in eqs.values():
        cm = v.get(key)
        if not cm.is_zero():
            m = cm.m
            break
    am = abs(m)
    phi_out = cm_zero(m)
    beta_out = cm_zero(m)
    H2_out = cm_zero(m)
    K_out = cm_zero(m)
    h1_out = cm_zero(m)

    for l in range(am, l_max + 1):
        Ylm = unnorm_Y(l, m)
        # Project all 8 remainders onto tilde{Y}_{l,m}
        sig_phi = project_u(eqs['G_phi'].get(key), l)
        sig_beta = project_u(eqs['G_beta'].get(key), l)
        sig_xx = project_u(eqs['G_xx'].get(key), l)
        sig_xA = project_u(eqs['G_xA_div'].get(key), l)
        sig_curl = project_u(eqs['G_xA_curl'].get(key), l)
        sig_tr = project_u(eqs['G_tr'].get(key), l)
        sig_tf = project_u(eqs['G_tf'].get(key), l)
        sig_tfa = project_u(eqs['G_tfa'].get(key), l)

        for part_idx in (0, 1):  # 0 = real, 1 = imag
            sp = sig_phi[part_idx]
            sb = sig_beta[part_idx]
            sxx = sig_xx[part_idx]
            sxA = sig_xA[part_idx]
            scurl = sig_curl[part_idx]
            str_ = sig_tr[part_idx]
            stf = sig_tf[part_idx]
            stfa = sig_tfa[part_idx]
            if all(e == ZERO for e in (sp, sb, sxx, sxA, scurl, str_, stf, stfa)):
                continue

            # Solve magnetic beta equation: L_l beta = -(x^2-1) Sig_beta
            if sb != ZERO:
                Sb = _clean(-(X**2 - ONE) * sb)
                b_l = solve_L_poly(l, Sb)
                term = Ylm.scale(b_l) if part_idx == 0 else Ylm.scale(b_l).mul_i()
                beta_out = beta_out.add(term)

            # Solve polar + axial (phi, H2, K, h1) equations
            if any(e != ZERO for e in (sp, sxx, sxA, scurl, str_, stf, stfa)):
                if l == 0:
                    p_l, H2_l, K_l = solve_polar_l0(sp, sxx, str_, odd_phi=True)
                    h1_l = ZERO
                elif l == 1:
                    p_l, H2_l, K_l = solve_polar_l1(sp, sxA, str_, sxx)
                    h1_l = ZERO
                else:
                    L = l * (l + 1)
                    H2_l = _clean(4 * stf / (L * (L - 2)))
                    S_l = _clean(
                        sr.diff(H2_l, X) * sr.rational(1, 2)
                        - X * H2_l / (X**2 - ONE)
                        + 2 * sxA / L
                        - (X**2 - ONE) * sp
                    )
                    p_l = solve_L_poly(l, S_l)
                    Kp_l = _clean((X * H2_l - 4 * p_l - 2 * (X**2 - ONE) * sxA / L) / (X**2 - ONE))
                    K_l = _clean((4 * X * Kp_l + (X**2 - ONE) * sr.diff(Kp_l, X) - X * sr.diff(H2_l, X) - (sr.rational(L, 2) + 2) * H2_l - str_) / (L - 2))
                    # Verify K' matches derivative of K!
                    assert _clean(sr.diff(K_l, X) - Kp_l) == ZERO, f'K prime mismatch at l={l}'
                    # Verify xx constraint!
                    res_xx = _clean(X * sr.diff(H2_l, X) - 2 * X * Kp_l - (X**2 - ONE) * sr.diff(Kp_l, X) + sr.rational(L, 2) * H2_l - 4 * sr.diff(p_l, X) + (X**2 - ONE) * sxx)
                    assert res_xx == ZERO, f'xx constraint failed at l={l}: {res_xx}'
                    # Axial h1 + tfa check
                    h1_l = _clean(2 * (X**2 - ONE) * scurl / (L * (L - 2)))
                    res_tfa = _clean(sr.rational(L * (L - 2), 2) * sr.diff(h1_l, X) + stfa)
                    assert res_tfa == ZERO, f'tfa constraint failed at l={l}: {res_tfa}'

                for val, target_var in ((p_l, 'phi'), (H2_l, 'H2'), (K_l, 'K'), (h1_l, 'h1')):
                    if val == ZERO:
                        continue
                    term = Ylm.scale(val) if part_idx == 0 else Ylm.scale(val).mul_i()
                    if target_var == 'phi':
                        phi_out = phi_out.add(term)
                    elif target_var == 'H2':
                        H2_out = H2_out.add(term)
                    elif target_var == 'K':
                        K_out = K_out.add(term)
                    else:
                        h1_out = h1_out.add(term)

    return (phi_out, beta_out, H2_out, K_out, h1_out)


def compute_cubic_obstruction(
    tides: list[tuple[str, int, int]],
    target: Key,
    l_out: int,
) -> dict[str, tuple[sr.Expr, sr.Expr]]:
    """Full end-to-end cubic obstruction computation!

    tides: list of (kind, l, m) where kind in {'E', 'B'}, corresponding to unnormalized tilde{Y}_{l,m}.
    target: exponent tuple of total degree 3 (e.g. (2, 1) for p^2 q, or (1, 1, 1) for p1 p2 p3).
    l_out: output multipole to project onto (with m_out = sum(target[i] * tides[i][2])).

    Returns dict with keys 'I_phi' and 'I_beta' (each a (re, im) pair of exact symrs rationals,
    in the unnormalized tilde{Y} basis!).
    """
    assert sum(target) == 3
    n_tides = len(tides)
    phi = PSeries(target)
    beta = PSeries(target)
    H2 = PSeries(target)
    K = PSeries(target)
    h1 = PSeries(target)

    # Order 1: populate linear tides
    for idx, (kind, l, m) in enumerate(tides):
        k1 = tuple(1 if j == idx else 0 for j in range(n_tides))
        if not key_le(k1, target):
            continue
        Ylm = unnorm_Y(l, m)
        T = T_poly(l)
        if kind == 'E':
            phi.data[k1] = Ylm.scale(T)
            K.data[k1] = Ylm.scale(linear_K_from_T(l))
        elif kind == 'B':
            beta.data[k1] = Ylm.scale(T)
        else:
            raise ValueError(f'Unknown tide kind: {kind}')

    # Verify order-1 equations vanish identically!
    # Order 2: compute remainders for all degree-2 subkeys
    deg2_keys = [k for k in subkeys_of(target) if sum(k) == 2]
    eqs_2 = compute_field_equations(target, phi, beta, H2, K, h1)
    # Check linear residuals are zero!
    for k1 in [k for k in subkeys_of(target) if sum(k) == 1]:
        for name, ser in eqs_2.items():
            assert ser.get(k1).is_zero(), f'Linear eq {name} nonzero at {k1}: {ser.get(k1)}'

    for k2 in deg2_keys:
        # Max l at order 2 is sum of l's of the two tides in k2
        l_max_2 = sum(k2[i] * tides[i][1] for i in range(n_tides))
        p2, b2, H2_2, K_2, h1_2 = solve_order_n_key(k2, eqs_2, l_max_2)
        if not p2.is_zero(): phi.data[k2] = p2
        if not b2.is_zero(): beta.data[k2] = b2
        if not H2_2.is_zero(): H2.data[k2] = H2_2
        if not K_2.is_zero(): K.data[k2] = K_2
        if not h1_2.is_zero(): h1.data[k2] = h1_2

    # Order 3: evaluate field equations with order-3 fields set to zero!
    eqs_3 = compute_field_equations(target, phi, beta, H2, K, h1)
    # Sanity check: all order-2 equations must now vanish identically!
    for k2 in deg2_keys:
        for name, ser in eqs_3.items():
            assert ser.get(k2).is_zero(), f'Quadratic eq {name} nonzero at {k2}: {ser.get(k2)}'

    # Extract cubic source at l_out for both phi and beta!
    L_out = l_out * (l_out + 1)
    T_out = T_poly(l_out)

    sig_phi = project_u(eqs_3['G_phi'].get(target), l_out)
    sig_xA = project_u(eqs_3['G_xA_div'].get(target), l_out)
    sig_tf = project_u(eqs_3['G_tf'].get(target), l_out)
    sig_beta = project_u(eqs_3['G_beta'].get(target), l_out)

    I_phi = []
    I_beta = []
    S_phi_list = []
    S_beta_list = []
    for part_idx in (0, 1):
        H2_3 = _clean(4 * sig_tf[part_idx] / (L_out * (L_out - 2)))
        S_phi = _clean(
            sr.diff(H2_3, X) * sr.rational(1, 2)
            - X * H2_3 / (X**2 - ONE)
            + 2 * sig_xA[part_idx] / L_out
            - (X**2 - ONE) * sig_phi[part_idx]
        )
        S_beta = _clean(-(X**2 - ONE) * sig_beta[part_idx])
        S_phi_list.append(S_phi)
        S_beta_list.append(S_beta)
        # The horizon poles of the separate source terms are removable in
        # the weighted integrand. Cancel them before definite integration.
        weighted_phi = _clean(T_out * S_phi)
        weighted_beta = _clean(T_out * S_beta)
        I_phi.append(_clean(sr.integrate(weighted_phi, (X, -ONE, ONE))))
        I_beta.append(_clean(sr.integrate(weighted_beta, (X, -ONE, ONE))))

    return {
        'I_phi': (I_phi[0], I_phi[1]),
        'I_beta': (I_beta[0], I_beta[1]),
        'S_phi': (S_phi_list[0], S_phi_list[1]),
        'S_beta': (S_beta_list[0], S_beta_list[1]),
    }