"""Certify low-spin orthogonality using the magnetic Jacobi resolvent and radial ODE."""

from __future__ import annotations

import sys
from fractions import Fraction
from functools import cache
from math import factorial, prod
from pathlib import Path

import symrs as sr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from general_multipole import complex_channels, crossing
from toda_mhv import mhv_channels, radial_channels


def main():
    verify_product_algebra()
    verify_residue_algebra()
    verify_local_identities()
    verify_factored_dipole_proof()
    print(
        "PASS SymRS all-rank pole identities, direct inverse transfer, zero singlet bulk, "
        "dipole boundary primitive and diagonal normalizations",
        flush=True,
    )
    check_diagrams()
    check_catalog()


def poly(expr):
    """Canonical coefficients in Q[rank parameters, x, four Legendre jets]."""
    return expr.to_polynomial().to_expr()


def zero(expr, label):
    assert poly(expr).is_zero(), label


class Jets:
    """Products of Legendre derivatives at two adjacent pairs; delta = D d/dx."""

    def __init__(self, r, k):
        self.r, self.k = r, k
        self.x, self.p, self.q, self.u, self.v = sr.symbols("x p q u v")
        x, p, q, u, v = self.x, self.p, self.q, self.u, self.v
        self.D = x**2 - 1
        self.variables = (x, p, q, u, v)
        self.rhs = (
            self.D,
            (r - 1) * q - (r + 1) * x * p,
            (r - 1) * x * q - (r + 1) * p,
            (k - 1) * v - (k + 1) * x * u,
            (k - 1) * x * v - (k + 1) * u,
        )

    def delta(self, expr):
        return poly(
            sum(
                f * sr.diff(expr, y)
                for y, f in zip(self.variables, self.rhs, strict=True)
            )
        )

    def cross(self, left, right, p0, q0, slope):
        """[z^-1] of the two Laurent products at infinity, minus fixed-pole residues."""
        D = self.D
        U, V = left, right
        s, t = U.s, U.A * U.C
        f = (1, s, s * s + 2 * t, s**3 + 2 * t * (3 * s - 2))
        omega = (t / 2, t * (s - 2) / 2)
        # j2,j1,j0 are divided by D. The 1/z coefficient is not.
        vec = {n: 0 for n in range(-1, 3)}
        for i in range(3):
            for j in range(3):
                for n in range(-1, i + j - 1):
                    vec[n] += 2 ** (i + j - 2 - n) * D * U.js[i] * V.js[j]
        vec[-1] += U.js[2] * V.jminus + U.jminus * V.js[2]
        for h, z in ((U, V), (V, U)):
            vec[0] += h.b * h.area_current(z.v1, self.delta(z.v1)) / 2
            vec[-1] += (
                2 * self.delta(h.ap) * h.lapse0 * z.v1
                - D * h.area0 * h.up * z.v1p
                - h.trace * h.area0 * self.delta(z.v1p)
                + h.b
                * h.area_current(z.v2 + h.d * z.v1, self.delta(z.v2 + h.d * z.v1))
                / 2
            )
        ax0 = D * U.ab * V.ab
        axminus = 2 * ax0 - D * (U.ab * V.ax(0) + V.ab * U.ax(0))
        result = (
            p0 * sum(f[n] * vec[n] for n in (0, 1, 2))
            + slope * sum(f[n + 1] * vec[n] for n in (-1, 0, 1, 2))
            + q0 * omega[0] * ax0
            + slope * (omega[0] * axminus + omega[1] * ax0)
        )
        for z in (0, 2):
            result -= (
                (q0 + slope * z) * (z - s) * D * U.ax(z) * V.ax(z) / (4 * (2 * z - 2))
            )
        return poly(result)

    def direct_primitive(self):
        """Move the direct dipole inverse onto the local source primitive Z."""
        x, D, u, v, k = self.x, self.D, self.u, self.v, self.k
        kp = v - x * u  # k P_{k-1}
        Z = (
            (k - 1) ** 3 * (k + 1) * x * kp**2
            + (k - 1) * (k + 1) * (3 * k * k - 4 * k - 5) * D * kp * u
            + 2 * (k - 1) * (k + 1) * (k * k - k - 3) * x * D * u * u
            - 4 * k * (k - 1) * (k + 1) * kp * u
        )
        return poly(Z)

    def direct(self):
        return -8 * self.D * self.p * self.q * self.direct_primitive()

    def singlet(self):
        first = Native(self, L(self.r - 1), L(self.k - 1), self.p, self.u)
        return self.cross(first, first, 1, 1, 0)

    def dipole_parts(self):
        """Regular local pieces times eta, in (direct, first cross, second cross) order."""
        r, k, p, q, u, v = self.r, self.k, self.p, self.q, self.u, self.v
        A, B, C, E = L(r - 1), L(r), L(k - 1), L(k)
        h, t = r + k - 2, k - r
        return (
            2 * r * k * self.direct(),
            self.cross(
                Native(self, A, C, p, u),
                Native(self, B, E, q, v),
                L(h + 1),
                L(h + 2),
                -1,
            ),
            self.cross(
                Native(self, B, C, q, u), Native(self, A, E, p, v), -L(t - 1), -L(t), 1
            ),
        )


class Native:
    """Laurent data of a polarized mixed Toda source (monic constants stripped)."""

    def __init__(self, ring, A, C, f, g):
        D, x, delta = ring.D, ring.x, ring.delta
        self.A, self.C, self.s, self.d = A, C, A + C, C - A
        self.area0, self.lapse0 = -2 * f, -(C - 2) * g
        self.ap = poly(2 * x * self.area0 + delta(self.area0))
        self.up = poly(2 * x * self.lapse0 + delta(self.lapse0))
        self.b = -delta(g)
        self.trace = -2 * g + 2 * x * self.b
        self.ab = poly(self.area0 * self.b)
        self.w = poly(self.area0 * self.up - self.ap * self.lapse0)
        coef = 2 * C * (C - 2)
        fg = f * g
        self.v1 = poly(coef * D * fg)
        self.v1p = poly(coef * (2 * x * fg + delta(fg)))
        self.v2 = poly(coef * ((self.s - 2) * D * fg + 2 * delta(f) * delta(g)))
        self.js = (
            poly(self.d * self.ax(0) / 2 + coef * delta(fg)),
            poly(self.w / 2 + (A + 1) * self.ab),
            -self.ab / 2,
        )
        self.jminus = poly(delta(self.v2) - 2 * x * self.v2)

    def area_current(self, y, delta_y):
        return self.area0 * delta_y - self.ap * y

    def ax(self, z):
        return self.w - (z + self.d - 2) * self.ab


def verify_local_identities():
    r, k = sr.symbols("r k")
    jets = Jets(r, k)
    x, D, p, q, u, v = jets.x, jets.D, jets.p, jets.q, jets.u, jets.v
    delta = jets.delta
    z = jets.direct_primitive()
    g = k * k - 1
    C, E = k * (k - 1), k * (k + 1)
    h2 = (C - 2) * (E - 2)
    a, b = Native(jets, r * (r - 1), C, p, u), Native(jets, r * (r + 1), E, q, v)
    U, V = D * a.lapse0, D * b.lapse0
    Dsource = (
        2 * (delta(a.up) * V + 2 * D * a.up * b.up + U * delta(b.up))
        - D * (a.up * b.up + h2 * a.b * b.b)
        + g * (D * (a.b * b.up + b.b * a.up) + delta(a.b * V + b.b * U))
        - a.trace * delta(b.up)
        - b.trace * delta(a.up)
    )
    zero(Dsource - delta(delta(z)) - 2 * x * delta(z), "direct inverse transfer")
    zero(jets.singlet(), "singlet smooth integrand")
    rp, ku = q - x * p, v - x * u
    U = (r - 1) * rp**2 - 2 * x * rp * p - (r + 1) * D * p * p
    V = (
        3 * (k - 1) * x * ku**2
        + (k * k + 7 - (k * k - 6 * k + 11) * x * x) * ku * u
        + x * (k * k - 3 * k + 4 - (k * k - 3 * k + 8) * x * x) * u * u
    )
    primitive = -8 * k * (k - 1) * (k + 1) * D * U * V
    zero(
        delta(primitive) - D * sum(jets.dipole_parts()),
        "dipole smooth integrand is an exact derivative",
    )


def verify_factored_dipole_proof():
    """Certify every intermediate step of the factored Lemma 4.4 proof in SymRS."""
    r, k = sr.symbols("r k")
    jets = Jets(r, k)
    x, D, p, q, u, v = jets.x, jets.D, jets.p, jets.q, jets.u, jets.v
    delta = jets.delta
    G = k * k - 1

    # 1. Compact Wronskian & bilinear definitions match original polynomials.
    B_r = poly(-(p * delta(q) - delta(p) * q))
    rp, ku = q - x * p, v - x * u
    B_orig = (r - 1) * rp**2 - 2 * x * rp * p - (r + 1) * D * p * p
    zero(B_r - B_orig, "B_r Wronskian identity")
    zero(delta(D * B_r) + 2 * r * D * D * p * q, "Legendre Green (D B_r)' = -2r D f_a f_{a+1}")

    X = u * v
    Y = (k + 1) * u * u + (k - 1) * v * v
    T = (k + 1) * u * u - (k - 1) * v * v
    V = poly(-3 * x * T + (2 - (k * k + 5) * D) * X)
    Z = poly(G * (x * (k * Y + T) + ((k * k - 7) * D - 2 * (k * k + 1)) * X))
    V_orig = (
        3 * (k - 1) * x * ku**2
        + (k * k + 7 - (k * k - 6 * k + 11) * x * x) * ku * u
        + x * (k * k - 3 * k + 4 - (k * k - 3 * k + 8) * x * x) * u * u
    )
    zero(V - V_orig, "compact bilinear V")
    zero(Z - jets.direct_primitive(), "compact bilinear Z")

    # 2. Closed 3D differential module for (X, Y, T) and direct source S_0 = L Z.
    zero(delta(X) - (-T - 2 * x * X), "delta(X)")
    zero(delta(Y) - (-2 * x * Y - 2 * k * x * T), "delta(Y)")
    zero(delta(T) - (4 * G * X - 2 * x * T - 2 * k * x * Y), "delta(T)")
    dZ_over_G = 8 * k * k * x * X - k * (3 * D + 4) * Y - 3 * (k * k - 2) * D * T
    zero(delta(Z) - G * dZ_over_G, "delta(Z)/G")
    S0_over_G = 6 * x * (k * (k * k - 3) * Y + 2 * T) - 4 * (k * k - 3) * (3 * k * k - 2) * X
    zero(delta(delta(Z)) + 2 * x * delta(Z) - D * G * S0_over_G, "S_0 = (D d_x^2 + 4x d_x) Z")

    # 3. Universal antisymmetrized 5-term Phi^- table on independent Casimirs & jets.
    A, Bs, C, Es, f, df, h, dh, g, dg, j, dj = sr.symbols("A Bs C Es f df h dh g dg j dj")
    al, be = C - 2, Es - 2
    Xc, Xs = C * al, Es * be
    # On Legendre derivatives, delta(y) = D y', delta(dy) = (L_y y - 2x dy).
    d_vars = (x, f, df, h, dh, g, dg, j, dj)
    # On Legendre derivatives, (D f)'' = L f => D(D f')' = (L - 2) D f - 2 x (D f').
    d_rhs = (
        D,
        df,
        (A - 2) * D * f - 2 * x * df,
        dh,
        (Bs - 2) * D * h - 2 * x * dh,
        dg,
        (C - 2) * D * g - 2 * x * dg,
        dj,
        (Es - 2) * D * j - 2 * x * dj,
    )

    def d_ind(expr):
        return poly(sum(rhs * sr.diff(expr, var) for var, rhs in zip(d_vars, d_rhs, strict=True)))

    def phi_five(Av, Bv, Cv, Ev, fv, dfv, hv, dhv, gv, dgv, jv, djv):
        """Five individual terms of Phi(f,h;g,j) in (W, dg, dj) = (D W_x, D g', D j') variables."""
        # U_i = -2 D f, l_i = -(C-2) D g, b_i = -D g' = -dg, t_i = -2 g - 2 x dg.
        a_i, a_l = -2 * fv, -2 * hv
        ap_i = 2 * x * a_i + d_ind(a_i)
        up_i = 2 * x * (-(Cv - 2) * gv) + d_ind(-(Cv - 2) * gv)
        b_i, b_l = -dgv, -djv
        t_i = -2 * gv - 2 * x * dgv
        B_i, B_l = a_i * b_i, a_l * b_l
        w_i = a_i * up_i - ap_i * (-(Cv - 2) * gv)
        X_l = Ev * (Ev - 2)
        fg_l = hv * jv
        v1_l = 2 * X_l * D * fg_l
        v1p_l = 2 * X_l * (2 * x * fg_l + d_ind(fg_l))
        v2_l = 2 * X_l * ((Bv + Ev - 2) * D * fg_l + 2 * dhv * djv)
        M1_l = 2 * X_l * ((Ev + 2 * Bv - 6) * D * hv * djv + 3 * (Ev - 2) * D * dhv * jv - 12 * x * dhv * djv)
        # Check M1_l matches Bv*Ev*W(U_l, l_l) - 2*Bv*X_l*(U_l*b_l) + W(D, v2_l).
        ap_l = 2 * x * a_l + d_ind(a_l)
        up_l = 2 * x * (-(Ev - 2) * jv) + d_ind(-(Ev - 2) * jv)
        w_l = a_l * up_l - ap_l * (-(Ev - 2) * jv)
        zero(D * (Bv * Ev * w_l - 2 * Bv * X_l * B_l) + (d_ind(v2_l) - 2 * x * v2_l) - M1_l, "M1_l formula")
        # Five exact unscaled terms of Phi(f, h; g, j).
        t1 = (X_l * (w_i + 2 * Av * B_i) * D * B_l - B_i * M1_l) / 2
        z_comb = v2_l + (Cv - Av) * v1_l
        t2 = b_i * (a_i * d_ind(z_comb) - ap_i * z_comb) / 2
        t3 = 2 * d_ind(ap_i) * (-(Cv - 2) * gv) * v1_l
        t4 = -D * a_i * up_i * v1p_l
        t5 = -t_i * a_i * d_ind(v1p_l)
        return (poly(t1), poly(t2), poly(t3), poly(t4), poly(t5))

    fwd = phi_five(A, Bs, C, Es, f, df, h, dh, g, dg, j, dj)
    swp = phi_five(Bs, A, C, Es, h, dh, f, df, g, dg, j, dj)
    Q, W = f * h, f * dh - df * h  # W = D * W_x(f, h), dg = D g', dj = D j'
    Del = A - Bs
    t_i_expr = -2 * g - 2 * x * dg
    # Paper 5-row table multiplied by 2 X_s D^2, expressed in (W, dg, dj).
    table_rows = (
        2 * Xs * (4 * D * Del * Q * dg * dj + W * (al * D * g * dj - 3 * be * D * dg * j + 12 * x * dg * dj)),
        2 * Xs * (-4 * D * Del * Q * dg * dj + W * (2 * dg * ((C + 2 * Es - 4) * D * j - 6 * x * dj))),
        2 * Xs * (4 * al * D * D * Del * Q * g * j),
        2 * Xs * (W * (-2 * al * D * (2 * x * g + dg) * j)),
        2 * Xs * (-2 * D * t_i_expr * Del * Q * j + 4 * W * t_i_expr * dj),
    )
    for idx, (f_t, s_t, expected) in enumerate(zip(fwd, swp, table_rows, strict=True), start=1):
        zero((f_t - s_t) - expected, f"Phi^- table row {idx}")

    def phi_minus(Cv, Ev, gv, dgv, jv, djv):
        alv, bev = Cv - 2, Ev - 2
        Xsv = Ev * bev
        return (
            8 * Xsv * D * Del * Q * ((1 + alv * D) * gv * jv + x * dgv * jv)
            + 2
            * Xsv
            * W
            * (
                -4 * x * alv * D * gv * jv
                + (D * alv - 8) * gv * djv
                + D * (bev + 4) * dgv * jv
                - 8 * x * dgv * djv
            )
        )

    phi_minus_fwd = phi_minus(C, Es, g, dg, j, dj)
    phi_minus_swp = phi_minus(Es, C, j, dj, g, dg)
    zero(sum(f_t - s_t for f_t, s_t in zip(fwd, swp, strict=True)) - phi_minus_fwd, "Phi^- summed formula")

    # 4. Opposite swap -> R_sum = 8 D Del Q J_cal + 2 D^2 W_x K_cal and adjacent reduction.
    J_cal = (C - Es) * (al * be * D + C + Es - 2) * g * j + x * (Xc * g * dj - Xs * dg * j)
    K_cal = (
        -4 * x * (be * Xc - al * Xs) * D * g * j
        + (Xc - Xs) * (al * D * g * dj + be * D * dg * j - 8 * x * dg * dj)
        + 8 * (Xs * g * dj - Xc * dg * j)
        + 4 * D * (Xc * g * dj - Xs * dg * j)
    )
    zero((phi_minus_swp - phi_minus_fwd) - (8 * D * Del * Q * J_cal + 2 * W * K_cal), "R_sum = 8 D Del Q J + 2 W (D K)")
    adj_subs = {C: k * (k - 1), Es: k * (k + 1), g: u, j: v, dg: delta(u), dj: delta(v)}
    zero(J_cal.subs(adj_subs) + k * (Z + G * V), "adjacent J_cal = -k(Z + G V)")
    zero(K_cal.subs(adj_subs) - 4 * k * G * delta(V), "adjacent D K_cal = 4 k G delta(V)")

    # 5. Crossed sum identity R_1 + R_2 = -8 k (D B_r)' Z - 8 k G (D B_r V)'.
    direct_part, c1, c2 = jets.dipole_parts()
    zero(D * (c1 + c2) + 8 * k * delta(D * B_r) * Z + 8 * k * G * delta(D * B_r * V), "factored R_1 + R_2")
    zero(direct_part - 8 * k * (-2 * r * D * p * q) * Z, "2rk I_D matches 8k (D B_r)' Z")
    print("PASS SymRS factored dipole Wronskian, 5-row Phi^- table, and (X,Y,T) proof", flush=True)


def rational_zero(expr, label):
    reduced = sr.cancel(expr, conditions=False)
    assert reduced.is_zero(), (label, reduced)


def verify_residue_algebra():
    A, C, ab, w, z, x = sr.symbols("A C ab w z x")
    s, d = A + C, C - A
    g = (d + z) / 2
    # Bare polar/axial vector numerators, before z W(D,v).
    axial = w - (z + d - 2) * ab
    bare = g * w - 2 * ab * (g * (g - 1) - C * z / 2)
    zero(
        bare
        - (-ab * z * z / 2 + (w / 2 + (A + 1) * ab) * z + d * axial.subs({z: 0}) / 2),
        "polar current Laurent coefficients",
    )
    rho = d * d - 2 * s
    # At z=2, W(D,v(2)) = -C W(area,lapse)/d, using the radial Wronskian.
    rational_zero(
        bare.subs({z: 2}) - 2 * C * w / d - rho * axial.subs({z: 2}) / (2 * d),
        "fixed dipole current ratio",
    )
    check_sphere_contractions()
    i, k, n = sr.symbols("i k n")
    h, t = sr.symbols("h t")
    # h=rank gap, t=sum+1, fixed gap induction increases each rank by one.
    for a0, f in ((0, -1 / (h * t)), (2, -h * t / ((h * h - 1) * (t * t - 1)))):
        rational_zero(
            f.subs({t: t + 2}) - f * (a0 - L(t)) / (a0 - L(t + 1)), "endpoint induction"
        )
        rational_zero(f.subs({t: h + 1}) - 1 / (a0 - L(h)), "endpoint base")
    zero(
        (L(i) - L(k)) ** 2
        - 2 * (L(i) + L(k))
        - ((i - k) ** 2 - 1) * ((i + k + 1) ** 2 - 1),
        "fixed-pole factorization",
    )
    # Ratio p/q=F_right/F_left, from the two changes at spectral endpoints.
    for u, b, vv, dd, p, q in (
        (i, i + 1, k, k + 1, L(i + k + 1) - z, L(i + k + 2) - z),
        (i + 1, i, k, k + 1, z - L(k - i - 1), z - L(k - i)),
    ):
        l, r = L(vv) - L(u), L(dd) - L(b)
        s0, s1 = L(vv) + L(u), L(dd) + L(b)
        zero(p.subs({z: 0}) * r - q.subs({z: 0}) * l, "scalar endpoint ratio")
        zero(
            p.subs({z: 2}) * (r * r - 2 * s1) * l
            - q.subs({z: 2}) * (l * l - 2 * s0) * r,
            "dipole endpoint ratio",
        )
    # Elimination of the homogeneous free action B_n, n>=2.
    N = L(n)
    I = 2 * N * N / (2 * n + 1) ** 2 * (1 / (2 * n + 3) + 1 / (2 * n - 1))
    Id = -2 * N / (2 * n + 1)
    rational_zero((8 * N - 6) * I + 4 * N * Id, "free homogeneous action")
    # From expansion of B and differentiation of its elementary boundary term.
    D = x * x - 1
    U, Up = sr.symbols("u0 up0")
    primitive = 2 * D * U * Up - 2 * (z + 1) * x * U**2
    dxprim = (
        sr.diff(primitive, x)
        + sr.diff(primitive, U) * Up
        + sr.diff(primitive, Up) * z * U / D
    )
    B = (z - 2) * (4 * U**2 - D * Up**2) + z * (D * Up - 2 * x * U) ** 2 / D
    rational_zero(B - dxprim - (8 * z - 6 + 4 * z / D) * U**2, "free Green identity")
    assert sr.integrate(
        sr.expand(4 * D**2 - 4 * x * x * D), (x, -1, 1)
    ).as_rational() == (16, 3)
    # Multiplicity and monic normalization after the sole double pole.
    A, B = L(i), L(i + 1)
    hL, hR = 3 * A / (2 * (2 * i + 1)), 3 * B / (2 * (2 * i + 3))
    qL, qR = A * (A - 2), B * (B - 2)
    nL, nR = 2 * qL / (2 * i + 1), 2 * qR / (2 * i + 3)
    a00 = sr.rational(16, 3) * (2 * qL * hL) ** 2 / (8 * hL)
    a11 = (
        sr.rational(16, 3)
        * (2 * qL * hL)
        * (2 * qR * hR)
        * (L(2 * i + 1) - 2)
        / (8 * hL * 2 * (i + 1) ** 2)
    )
    rational_zero(-2 * a00 / 32 + nL**2 * A * (2 * i + 1) / 16, "singlet diagonal")
    rational_zero(
        -a11 / 8 + nL * nR * i * (i + 2) * (2 * i + 1) * (2 * i + 3) / (8 * (i + 1)),
        "dipole diagonal",
    )


def verify_product_algebra():
    r, k, z = sr.symbols("r k z")
    jets = Jets(r, k)
    x, D, f, g, delta = jets.x, jets.D, jets.p, jets.u, jets.delta
    A, C = L(r - 1), L(k - 1)

    def DB(y):
        return delta(delta(y)) + 2 * x * delta(y) + 2 * D * y

    for y, lam in ((f, A), (g, C), (jets.q, L(r)), (jets.v, L(k))):
        zero(DB(y) - D * lam * y, "differentiated Legendre equation")
    zero(
        DB(f * g) - D * (A + C - 2) * f * g - 2 * delta(f) * delta(g),
        "radial product rule",
    )
    zero(
        delta(D * (f * delta(g) - delta(f) * g)) - (C - A) * D**2 * f * g,
        "radial Wronskian",
    )
    # Eigenvalues multiplying the scalar/axial linearizations in both vector traces.
    h, gap = r + k - 2, k - r
    zero(2 * r * k + A + C - z - (L(h + 1) - z), "parallel scalar insertion")
    zero(
        2 * (r + 1) * (k + 1) + A + C - 2 - z - (L(h + 2) - z),
        "parallel axial insertion",
    )
    zero(2 * r * k + z - L(r) - C - (z - L(gap - 1)), "second scalar insertion")
    zero(
        2 * (r - 1) * (k + 1) + z - L(r) - C + 2 - (z - L(gap)),
        "second axial insertion",
    )


def check_sphere_contractions():
    # Mixed tangent second derivatives in parallel geodesic frames; coordinates
    # of n,m are (0,0,1),(s,0,t), with oriented meridians (1,0,0),(t,0,-s).
    t, s = sr.symbols("t s")
    D = t * t - 1
    R, S, T, U, R2, S2, T2, U2 = sr.symbols("R S T U RR SS TT UU")

    def mixed(R, S, R2, S2):
        V, W = D * R2 + t * R, D * S2 + t * S
        return (
            (s * V + s * t * R - s * S, 0, t * V + W - s * s * R),
            (0, s * R, 0),
            (0, -s * S, 0),
            (s * R, 0, t * R + S),
        )

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True))

    a, b, c, d = mixed(R, S, R2, S2)
    e, f, g, h = mixed(T, U, T2, U2)
    actual = dot(a, h) + dot(d, e) - dot(b, g) - dot(c, f)
    target = D * (R * T + S * U + t * (R * U + S * T))
    dx = sr.diff(target, t) + sum(
        q * sr.diff(target, r) for r, q in ((R, R2), (S, S2), (T, T2), (U, U2))
    )
    coeff = actual.diff(s, 2) / 2
    zero(actual - actual.subs({s: 0}) - s * s * coeff, "parallel frame parity")
    zero(actual.subs({s: 0}) + (1 - t * t) * coeff - dx, "vector addition kernel")


def L(n):
    return n * (n + 1)


def monic_norm(n):
    return Fraction(
        2 ** (2 * n + 1) * factorial(n) ** 2 * factorial(n - 2) * factorial(n + 2),
        (2 * n + 1) * factorial(2 * n) ** 2,
    )


@cache
def legendre(n):
    x = sr.Symbol("x")
    if n == 0:
        return sr.integer(1)
    if n == 1:
        return x
    return poly(((2 * n - 1) * x * legendre(n - 1) - (n - 1) * legendre(n - 2)) / n)


@cache
def spectral_weights(u, v):
    """Independent exact Wigner, Jacobi-residue and radial-polynomial realizations."""
    from symrs.quantum import wigner_3j

    x = sr.Symbol("x")
    polar = range(abs(u - v), u + v + 1, 2)
    axial = range(abs(u - v) + 1, u + v, 2)

    def residues(poles, roots, mult):
        return {
            n: Fraction(
                mult * prod(L(n) - L(m) for m in roots),
                prod(L(n) - L(m) for m in poles if m != n),
            )
            for n in poles
        }

    G = residues(polar, axial, 1)
    O = {n: w / 4 for n, w in residues(axial, polar, -1).items()}

    def rat(w):
        return sr.rational(w.numerator, w.denominator)

    for j, w in (G | O).items():
        polar_node = j in G
        m = (0, 0, 0) if polar_node else (-2, 2, 0)
        c = wigner_3j((2 * u, 2 * v, 2 * j), m)
        num, den = (c * c).as_rational()
        assert (2 * j + 1) * (1 if polar_node else L(u) * L(v)) * Fraction(
            num, den
        ) == w, (u, v, j)
    zero(
        legendre(u) * legendre(v) - sum(rat(w) * legendre(j) for j, w in G.items()),
        "polar spectrum",
    )
    zero(
        sr.diff(legendre(u), x) * sr.diff(legendre(v), x)
        - sum(rat(w / L(j)) * sr.diff(legendre(j), x) for j, w in O.items()),
        "axial spectrum",
    )
    return G, O


def check_diagrams():
    """Test the direct transfer and both contour sums separately, including exceptional gaps."""
    r, k = sr.symbols("r k")
    jets = Jets(r, k)
    x = jets.x
    parts = jets.dipole_parts()
    examples = (
        (2, 2),
        (4, 4),
        (2, 3),
        (3, 2),
        (2, 4),
        (4, 2),
        (3, 6),
        (6, 3),
        (8, 9),
        (10, 10),
    )
    for a, c in examples:
        ranks = (a, a + 1, c, c + 1)
        scale = prod(
            Fraction(2**j * factorial(j) * factorial(j - 2), factorial(2 * j))
            for j in ranks
        )
        eta = 2 * (a + 1) * (c + 1)
        values = {r: sr.integer(a + 1), k: sr.integer(c + 1)}
        for v, j in zip((jets.p, jets.q, jets.u, jets.v), ranks, strict=True):
            values[v] = sr.diff(legendre(j), x)
        computed = []
        for local in parts:
            integral = sr.integrate(poly(local.subs(values)), (x, -1, 1))
            computed.append(scale * Fraction(*integral.as_rational()) / eta)
        if a == c:
            A, B = L(a), L(a + 1)
            computed[1] += scale * Fraction(
                4 * a * (a + 2) * A * (A - 2) * B * (B - 2), a + 1
            )
        expected = [
            sum(crossing(ranks, j, 1, p) * y for j, y in row.items())
            for p, row in enumerate(radial_channels(ranks))
        ]
        assert computed == expected, (
            "direct and two recoupled exchanges",
            ranks,
            computed,
            expected,
        )
    print(
        f"PASS {3 * len(examples)} individual dipole diagrams at equal, adjacent, and separated ranks",
        flush=True,
    )


def check_catalog():
    sectors = 0
    crossings = 0
    for a in range(2, 11):
        for c in range(2, 11):
            na, nb = monic_norm(a), monic_norm(a + 1)
            wanted = (
                -L(a) * (2 * a + 1) * na * na / 16,
                -Fraction(a * (a + 2) * (2 * a + 1) * (2 * a + 3), 8 * (a + 1))
                * na
                * nb,
            )
            for J in (0, 1):
                ranks = (a, a + J, c, c + J)
                val = wanted[J] if a == c else Fraction(0)
                assert mhv_channels(ranks)[J] == val, ("Toda", ranks, J, val)
                assert complex_channels(ranks)[J] == val, ("real Ernst", ranks, J, val)
                sectors += 1
                for pair in (1, 2):
                    u = a if pair == 1 else a + J
                    G, O = spectral_weights(u, c)
                    if J:
                        eta = 2 * (a + 1) * (c + 1)
                        h = a + c if pair == 1 else c - a
                        p, q, slope = (
                            (L(h + 1), L(h + 2), -1)
                            if pair == 1
                            else (-L(h - 1), -L(h), 1)
                        )
                    else:
                        eta, p, q, slope = 1, 1, 1, 0
                    for j, w in (G | O).items():
                        pred = ((p if j in G else q) + slope * L(j)) * w / eta
                        assert crossing(ranks, j, J, pair) == pred, (
                            "crossing",
                            ranks,
                            pair,
                            j,
                            J,
                        )
                        crossings += 1
    for ranks, J, value in (
        ((2, 4, 3, 5), 2, Fraction(1024, 135135)),
        ((2, 3, 4, 5), 2, Fraction(128, 405405)),
        ((2, 3, 4, 5), 3, Fraction(512, 9009)),
    ):
        assert mhv_channels(ranks)[J] == value == complex_channels(ranks)[J], (ranks, J)
    print(
        f"PASS {sectors} ordered projections (2<=a,ell<=10) in both independent radial kernels; "
        f"{crossings} exact angular weights and three nonzero higher-spin controls",
        flush=True,
    )


if __name__ == "__main__":
    main()
