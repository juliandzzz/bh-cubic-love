"""Exact certificates for the coaxial Schwarzschild Ernst and Toda constructions.

Run with: python -B verification/sec4_axisymmetric_ernst.py.
The all-orders argument is algebraic; the order-six inversion below is an
independent check, not an extrapolation from any finite cutoff.
"""

import sys
from fractions import Fraction as Q
from functools import cache
from math import factorial
from pathlib import Path

import symrs as sr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from toda_mhv import mhv_channels, radial_channels

x, u = sr.symbols("x u")


def poly(expr):
    return sr.polynomial(expr, [x, u])


def rat(n):
    n = Q(n)
    return sr.rational(n.numerator, n.denominator)


Z, I, X, U, D, S = map(poly, (0, 1, x, u, x * x - 1, 1 - u * u))
TWO, FOUR, SIX = map(poly, (2, 4, 6))


def equal(a, b):
    # Polynomial.__eq__ is object identity; native ring subtraction tests equality.
    assert (a - b).term_count == 0, (a - b).to_expr()


def rational_identity(expr):
    assert sr.cancel(expr, conditions=False) == sr.integer(0), expr


def terms(p):
    for (i, j), coeff in p.terms():
        num, den = coeff.as_rational()
        yield (i, j, Q(num, den))


@cache
def basis(j, spin):
    # Monic ordinary Legendre, or its second derivative (unknown Q/D).
    out = sr.legendre_p(j + spin, x).diff(x, spin)
    coeff = {i: c for i, _, c in terms(poly(out))}
    return {i: c / coeff[j] for i, c in coeff.items()}


def transform(a, spin, inverse=False):
    a = dict(a)
    out = {}
    for n in range(max(a, default=-1), -1, -1):
        c = a.get(n, Q(0))
        if not c:
            continue
        if not inverse:
            out[n] = c
        for j, b in basis(n, spin).items():
            if inverse:
                out[j] = out.get(j, 0) + c * b
            else:
                a[j] = a.get(j, 0) - c * b
    return {j: c for j, c in out.items() if c}


def axis_transform(grid, slot, spin, inverse=False):
    groups = {}
    for (i, j), c in grid.items():
        a, b = (j, i) if slot == 0 else (i, j)
        groups.setdefault(a, {})[b] = c
    return {
        ((j, i) if slot == 0 else (i, j)): v
        for i, g in groups.items()
        for j, v in transform(g, spin, inverse).items()
    }


def expression(grid):
    return poly(
        sum(
            (
                rat(c) * (x**i if i else 1) * (u**j if j else 1)
                for (i, j), c in grid.items()
            ),
            sr.integer(0),
        )
    )


def lap(p, spin=0):
    angular = (S * p.diff(u)).diff(u)
    if spin:
        return D * p.diff(x, 2) + SIX * (X * p.diff(x) + p) + angular
    return (D * p.diff(x)).diff(x) + angular


def invert(source, spin):
    grid = {(i, j): c for i, j, c in terms(source)}
    coeff = axis_transform(axis_transform(grid, 1, 0), 0, spin)
    out = {}
    for (i, j), c in coeff.items():
        n = i + spin
        assert n != j, ("resonance", spin, n, c)
        out[i, j] = c / (n * (n + 1) - j * (j + 1))
    ans = expression(axis_transform(axis_transform(out, 0, spin, True), 1, 0, True))
    equal(lap(ans, spin), source)
    return ans


def dot(a, b):
    return D * a.diff(x) * b.diff(x) + S * a.diff(u) * b.diff(u)


def ernst_series(e, b, order):
    # P and R=Q/D, with every free polynomial at higher orders set to zero.
    p = [Z, poly(sum(c * sr.legendre_p(j, x) * sr.legendre_p(j, u) for j, c in e))]
    r = [
        Z,
        poly(
            sum(
                c
                * rat(1 / basis_lead(j, 2))
                * sr.legendre_p(j, x).diff(x).diff(x)
                * sr.legendre_p(j, u)
                for j, c in b
            )
        ),
    ]
    equal(lap(p[1]), Z)
    equal(lap(r[1], 2), Z)
    q = [D * a for a in r]
    for n in range(2, order + 1):
        se, sb = Z, Z
        for i in range(1, n):
            j = n - i
            se += (
                dot(p[i], p[j])
                - p[i] * lap(p[j])
                - dot(q[i], q[j])
                - FOUR * q[i] * (q[j].diff(x) + r[j])
            )
            sb += (
                TWO * (p[i].diff(x) * q[j].diff(x) + S * p[i].diff(u) * r[j].diff(u))
                + FOUR * r[i] * p[j].diff(x)
                - p[i] * lap(r[j], 2)
            )
        p.append(invert(se, 0))
        r.append(invert(sb, 2))
        q.append(D * r[-1])
    return p, r


@cache
def basis_lead(j, spin):
    return Q(factorial(2 * j), 2**j * factorial(j) * factorial(j - spin))


def mul(a, b):
    return [sum((a[i] * b[n - i] for i in range(n + 1)), Z) for n in range(len(a))]


def inverse_unit(a):
    equal(a[0], I)
    out = [I]
    for n in range(1, len(a)):
        out.append(-sum((a[i] * out[n - i] for i in range(1, n + 1)), Z))
    return out


def at(p, **coords):
    return poly(p.to_expr().subs({x if k == "x" else u: v for k, v in coords.items()}))


def primitive(p, slot):
    return expression(
        {
            (i + (slot == 0), j + (slot == 1)): c / ((i if slot == 0 else j) + 1)
            for i, j, c in terms(p)
        }
    )


def geometry(p, r):
    h = [I, *p[1:]]
    hi = inverse_unit(h)
    ax = mul([v.diff(x) for v in h], hi)
    au = mul([v.diff(u) for v in h], hi)
    bx = mul([(X + I) * (TWO * v + (X - I) * v.diff(x)) for v in r], hi)
    bu = mul([D * v.diff(u) for v in r], hi)
    xx = [a + b for a, b in zip(mul(ax, ax), mul(bx, bx))]
    uu = [a + b for a, b in zip(mul(au, au), mul(bu, bu))]
    xu = [a + b for a, b in zip(mul(ax, au), mul(bx, bu))]
    wx = mul([-S * (X + I) * (X + I) * v.diff(u) for v in r], mul(hi, hi))
    wu = mul(
        [(X + I) * (X + I) * (X + I) * (TWO * v + (X - I) * v.diff(x)) for v in r],
        mul(hi, hi),
    )
    hessden = FOUR * (X * X - U * U)
    omega = []
    for i, (aa, bb, ab, ix, iu) in enumerate(zip(xx, uu, xu, ax, au)):
        w = primitive(wx[i], 0)
        w -= at(w, x=-1)
        omega.append(w)
        equal(w.diff(u), wu[i])
        equal(at(w, u=1), Z)
        equal(at(w, u=-1), Z)
        equal(at(w, x=-1), Z)
        # D times the raw twist-flux integral; the undensitized integrand has a pole.
        iw = primitive(wu[i], 1)
        equal(at(iw, u=1), at(iw, u=-1))
        dgx = (
            S * (X * (D * aa + FOUR * ix - S * bb) - TWO * U * (D * ab + TWO * iu))
        ).div_exact(hessden)
        dgu = (
            U * D * (D * aa + FOUR * ix - S * bb) + TWO * X * S * (D * ab + TWO * iu)
        ).div_exact(hessden)
        equal(dgx.diff(u), dgu.diff(x))
        equal(at(dgx, u=1), Z)
        equal(at(dgx, u=-1), Z)
        equal(at(dgu, x=1), at(iu, x=1))
        equal(at(dgu, x=-1), -at(iu, x=-1))
        # On the horizon the Komar angular integrand is -2 omega_H.
        ih = primitive(at(w, x=1), 1)
        equal(at(ih, u=1), at(ih, u=-1))
    # Axial Komar density remains polynomial even at the auxiliary x=-1.
    k = [v.div_exact(S * (X + I) * (X + I) * (X + I)) for v in omega]
    tail = mul(mul(h, h), mul(mul(k, k), wx))
    ff = [(TWO * X - FOUR) if i == 0 else -TWO * D * v for i, v in enumerate(ax)]
    for v, t, dxw in zip(mul(ff, omega), tail, wx):
        j = v - D * dxw - S * D * D * (X + I) * (X + I) * t
        ij = primitive(j, 1)
        equal(at(ij, u=1), at(ij, u=-1))
    qm = mul(mul(h, h), mul(k, wx))
    for n, (a, t) in enumerate(zip(ax, qm)):
        density = D * a + (X - I) * D * t + (TWO if n == 0 else Z)
        im = primitive(density, 1)
        equal(at(im, u=1) - at(im, u=-1), FOUR if n == 0 else Z)
    return [at(v, x=1, u=1).to_expr() - at(v, x=1, u=-1).to_expr() for v in h]


def check_series():
    seeds = [
        ([(2, 1)], [(2, 1)]),
        ([(2, 1)], [(3, 1)]),
        ([(2, 1), (3, 3)], [(2, 1), (3, 2)]),
    ]
    for e, b in seeds:
        p, r = ernst_series(e, b, 6)
        defect = geometry(p, r)
        assert defect[1] == sr.integer(6 if len(e) == 2 else 0)
        if len(e) == 1:
            assert all(v == sr.integer(0) for v in defect)
        print(
            f"PASS E{e} B{b}: both PDEs, all resonances, gamma, twist and J through n=6; "
            f"first-order north-minus-south H = {defect[1]}"
        )


def check_field_jets():
    # Derive the two reduced equations from the original complex Ernst equation.
    h, hx, hu, hxx, huu, b, bx, bu, bxx, buu = sr.symbols(
        "h hx hu hxx huu b bx bu bxx buu"
    )

    def dx(v):
        return (
            v.diff(x)
            + v.diff(h) * hx
            + v.diff(hx) * hxx
            + v.diff(b) * bx
            + v.diff(bx) * bxx
        )

    def du(v):
        return (
            v.diff(u)
            + v.diff(h) * hu
            + v.diff(hu) * huu
            + v.diff(b) * bu
            + v.diff(bu) * buu
        )

    dd, ss = x * x - 1, 1 - u * u

    def L(v):
        return dx(dd * dx(v)) + du(ss * du(v))

    def g(v, w):
        return dd * dx(v) * dx(w) + ss * du(v) * du(w)

    bg = (x - 1) / (x + 1)
    q, f, omega = dd * b, bg * h, (x - 1) ** 2 * b
    expected = h * L(h) - g(h, h) + g(q, q) + 4 * q * (dx(q) + b)
    rational_identity((f * L(f) - g(f, f) + g(omega, omega)) / bg**2 - expected)
    expected = dd * (
        h * (dd * bxx + 6 * x * bx + 6 * b + du(ss * bu))
        - 2 * (hx * dx(q) + ss * hu * bu)
        - 4 * b * hx
    )
    rational_identity((f * L(omega) - 2 * g(f, omega)) / bg**2 - expected)
    # Generic Legendre eigenvalue; no sampling in rank or exchanged spin.
    p, v, l, j = sr.symbols("p v L J")

    def deriv(e):
        return e.diff(x) + e.diff(p) * v + e.diff(v) * (l * p - 2 * x * v) / dd

    def B(e):
        return dd * deriv(deriv(e)) + 4 * x * deriv(e)

    t = l * p - 2 * x * v  # D P_l-double-prime; irrelevant monic factor suppressed
    rational_identity(deriv(deriv(dd * t)) - l * (l - 2) * p)
    rational_identity(B(p) - 2 * l * p + t)
    rational_identity(B(t) - l * (l - 2) * p + 2 * t)

    def W(a, b):
        return a * deriv(b) - deriv(a) * b

    def axial(a, op, shift, h):
        return (W(a, op) - 2 * a * shift * h) / dd

    a2, al = -2 * x * dd, -2 * dd * v
    op, op2 = -deriv(dd * t), -4 * x * dd
    rational_identity(
        axial(a2, op, -t, (l + j - 6) / 2 - 1) + 2 * (dd * deriv(t) + (j - 4) * x * t)
    )
    rational_identity(
        axial(al, op2, -dd, (6 + j - l) / 2 - 1) - 2 * ((l - j) * dd * v - 4 * x * t)
    )
    print(
        "PASS unrestricted Ernst jets, generic Legendre lifts and both oriented axial currents"
    )


def check_lax_identities():
    # Rational parametrization sqrt(f0)=a, sqrt((1-u)/(1+u))=b.
    a, b, t = sr.symbols("a b t")
    xx, uu = (1 + a * a) / (1 - a * a), (1 - b * b) / (1 + b * b)
    sd, ss = 2 * a / (1 - a * a), 2 * b / (1 + b * b)
    rho = sd * ss
    w = xx * uu + rho * (1 / t - t) / 2
    d = lambda c, v: 1 - rho * v / ((xx - c) * (1 + uu))
    for c in (-1, 1):
        rational_identity(w - c - (xx - c) * (1 + uu) * d(c, t) * d(c, -1 / t) / 2)
    ap = uu * sd + ss * ((xx - 1) / t - (xx + 1) * t) / 2
    rational_identity(ap**2 - a * a * (d(1, t) / d(-1, t)) ** 2 * (w + 1) ** 2)
    r, z = sr.symbols("r z")
    w = z + r * (1 / t - t) / 2
    vt = [t * (1 - t * t) / (r * (1 + t * t)), 2 * t * t / (r * (1 + t * t))]
    for y, v in zip((r, z), vt):
        rational_identity(w.diff(y) + v * w.diff(t))
    rational_identity(
        vt[1].diff(r) + vt[0] * vt[1].diff(t) - vt[0].diff(z) - vt[1] * vt[0].diff(t)
    )
    # Residue condition at the two branch points fixes both Lax numerators.
    ar, az = sr.symbols("ar az")
    nr, nz = -t * az - t * t * ar, t * ar - t * t * az
    rational_identity((nr + t * nz) / (1 + t * t) + t * az)
    print("PASS bare monodromy, cleared dressing, fixed-w derivatives and Lax residues")


def ladd(a, b):
    return {
        k: p for k in a.keys() | b.keys() if (p := a.get(k, Z) + b.get(k, Z)).term_count
    }


def lneg(a):
    return {k: -v for k, v in a.items()}


def lprod(a, b):
    # t^odd has a factored rho; thus odd times odd restores rho^2=DS.
    out = {}
    for i, p in a.items():
        for j, q in b.items():
            pq = p * q
            if i % 2 and j % 2:
                pq *= D * S
            out[i + j] = out.get(i + j, Z) + pq
    return {k: v for k, v in out.items() if v.term_count}


def lscale(a, n):
    return {k: v * poly(rat(n)) for k, v in a.items()}


def matrix(f):
    return tuple(tuple(f(i, j) for j in range(2)) for i in range(2))


def madd(a, b, *, subtract=False):
    return matrix(lambda i, j: ladd(a[i][j], lneg(b[i][j]) if subtract else b[i][j]))


def mproject(a, *, negative):
    return matrix(
        lambda i, j: {k: v for k, v in a[i][j].items() if (k < 0) == negative}
    )


def mprod(a, b):
    return matrix(lambda i, j: ladd(lprod(a[i][0], b[0][j]), lprod(a[i][1], b[1][j])))


def msharp(a):
    return matrix(lambda i, j: {-k: (-v if k % 2 else v) for k, v in a[j][i].items()})


def check_dressing(order=3):
    # Independent factorization of one noncommuting loop, without a PDE inverse.
    w = {-1: poly(rat(Q(1, 2))), 0: X * U, 1: poly(rat(Q(-1, 2)))}
    one = {0: I}
    w2, w3 = lprod(w, w), lprod(lprod(w, w), w)
    p = lscale(
        ladd(ladd(lscale(w3, 15), lscale(w2, 3)), ladd(lscale(w, -9), lneg(one))),
        Q(1, 4),
    )
    a = {
        -2: S * (X - I) * (X - I) * poly(rat(Q(1, 4))),
        -1: U * (X - I),
        0: D * (U * U - S * poly(rat(Q(1, 2)))),
        1: -U * (X + I),
        2: S * (X + I) * (X + I) * poly(rat(Q(1, 4))),
    }
    b = lprod(a, ladd(one, lscale(w, 2)))
    identity = matrix(lambda i, j: one if i == j else {})
    c, gp = [identity], one
    for n in range(1, order + 1):
        gp = lprod(gp, lneg(p))
        c.append(((p if n == 1 else {}, b if n == 1 else {}), ({}, gp)))
    left, right = [identity], [identity]
    h11, h12, h22 = [I], [Z], [I]
    for n in range(1, order + 1):
        res = matrix(lambda i, j: {})
        for k in range(n + 1):
            res = madd(res, mprod(msharp(c[k]), c[n - k]))
        for k in range(1, n):
            res = madd(res, mprod(left[k], right[n - k]), subtract=True)
        left.append(mproject(res, negative=True))
        right.append(mproject(res, negative=False))
        h11.append(res[0][0].get(0, Z))
        h12.append(res[0][1].get(0, Z))
        h22.append(res[1][1].get(0, Z))
        equal(res[1][0].get(0, Z), h12[-1])
        equal(at(h12[-1], x=1), Z)
        equal(at(h12[-1], x=-1), Z)
    for n, (prod, cross) in enumerate(zip(mul(h11, h22), mul(h12, h12))):
        equal(prod - cross, I if n == 0 else Z)
    h = inverse_unit(h22)
    q = mul(h, h12)
    r = [v.div_exact(D) for v in q]
    nofree_p, nofree_r = ernst_series([(2, 1), (3, 3)], [(2, 1), (3, 2)], 1)
    equal(h[1], nofree_p[1])
    equal(r[1], nofree_r[1])
    for n in range(1, order + 1):
        e = sum(
            (
                h[i] * lap(h[n - i])
                - dot(h[i], h[n - i])
                + dot(q[i], q[n - i])
                + FOUR * q[i] * (q[n - i].diff(x) + r[n - i])
                for i in range(n + 1)
            ),
            Z,
        )
        bmag = sum(
            (
                h[i] * lap(r[n - i], 2)
                - TWO
                * (
                    h[i].diff(x) * q[n - i].diff(x)
                    + S * h[i].diff(u) * r[n - i].diff(u)
                )
                - FOUR * r[i] * h[n - i].diff(x)
                for i in range(n + 1)
            ),
            Z,
        )
        equal(e, Z)
        equal(bmag, Z)
    print(
        f"PASS mixed triangular loop reconstruction: det, symmetry, divisibility, seeds and Ernst PDE through n={order}"
    )


def check_weyl_jets():
    r, a, b, c, d, v, f, fr, fz = sr.symbols("r a b c d v f fr fz")
    norm = a * a + b * b
    e = a / r - c + v * norm * f  # u_zz constrained by Lu=v |grad u|^2 f
    p = a / (r * norm) + v * f / 2
    pr = (c - a / r) / (r * norm) - 2 * a * (a * c + b * d) / (r * norm**2) + v * fr / 2
    pz = d / (r * norm) - 2 * a * (a * d + b * e) / (r * norm**2) + v * fz / 2
    kr = -r * (a * pr - b * pz + p * p * (a * a - b * b)) - (a * c + b * d) / norm
    kz = -r * (a * pz + b * pr + 2 * p * p * a * b) - (a * d + b * e) / norm
    for jet in (kr, kz):
        rational_identity(jet.subs({v: 0}))
    er, ez = kr.diff(v).subs({v: 0}), kz.diff(v).subs({v: 0})
    rational_identity((a * er + b * ez) / norm + f + r * fr / 2)
    rational_identity(r * (-b * er + a * ez) / norm + r * r * fz / 2)
    # Eliminated scalar action differs from the Weyl square only by a divergence.
    q = c + e - a / r
    lhs = -r * ((q + 2 * a / r) ** 2 - q * q) / (2 * norm)
    rational_identity(lhs + 2 * ((a * c + b * d) + (a * e - b * d)) / norm)
    print(
        "PASS arbitrary Weyl 2-jets: divergence, metric quadratures and regular lapse"
    )


def cylindrical_laplacian(v, dimension):
    return (
        FOUR * X * v.diff(x).diff(x)
        + poly(2 * (dimension - 1)) * v.diff(x)
        + v.diff(u).diff(u)
    )


def harmonic(trace, dimension):
    # Here x denotes rho^2 and u denotes z; data are polynomials on rho=0.
    term = poly(trace)
    out, power, n = term, I, 0
    while term.diff(u).diff(u).term_count:
        n += 1
        term = -term.diff(u).diff(u) * poly(
            rat(Q(1, 2 * n * (2 * (n - 1) + dimension - 1)))
        )
        power *= X
        out += power * term
    equal(cylindrical_laplacian(out, dimension), Z)
    return out


def to_prolate(v):
    return poly(v.to_expr().subs({x: (x * x - 1) * (1 - u * u), u: x * u}))


def cylindrical_inverse(source):
    out = Z
    while source.term_count:
        part = primitive(primitive(source, 1), 1)
        out += part
        source = part.diff(u).diff(u) - cylindrical_laplacian(part, 5)
    return out


def opposite_parity_inverse(source):
    src = source.div_exact(D * S)
    grid = {(i, j): c for i, j, c in terms(src)}
    coeff = axis_transform(axis_transform(grid, 1, 1), 0, 1)
    assert all((i - j) % 2 for i, j in coeff)
    data = {
        (i, j): v / ((i + 1) * (i + 2) - (j + 1) * (j + 2))
        for (i, j), v in coeff.items()
    }
    out = (
        D * S * expression(axis_transform(axis_transform(data, 0, 1, True), 1, 1, True))
    )
    equal(D * out.diff(x).diff(x) + S * out.diff(u).diff(u), source)
    return out


def check_coaxial_inverse():
    for a in range(2, 7):
        b = harmonic(-sr.legendre_p(a, u).diff(u) / 4, 3)
        area = primitive(b.diff(u), 0) * poly(rat(Q(1, 2)))
        equal(area.diff(u), -TWO * X * b.diff(x))
        ap = to_prolate(area)
        k = TWO * (U * to_prolate(b) - X * ap.div_exact(D))
        equal(k, poly(-sr.legendre_p(a, x).diff(x) * sr.legendre_p(a, u) / 2))
        for ell in range(2, 7):
            la = ell * (ell + 1)
            f = harmonic(sr.legendre_p(ell, u), 5)
            fp = to_prolate(f)
            vo = poly(
                (x * x - 1) ** 2
                * sr.legendre_p(ell, x).diff(x).diff(x)
                * sr.legendre_p(ell, u)
                * rat(Q(1, la * (la - 2)))
            )
            equal(D * vo.diff(x).diff(x) + S * vo.diff(u).diff(u), D * fp)
            opposite_parity_inverse(TWO * D * ap.diff(x) * fp)
            rhs = (
                FOUR * X * area.diff(x) * area.diff(x) + area.diff(u) * area.diff(u)
            ) * f
            v = cylindrical_inverse(rhs.div_exact(X))
            equal(cylindrical_laplacian(v, 5) * X, rhs)
            # Rectangular auxiliary integral of the Weyl W^2 bulk density is odd.
            signed = (X * X - U * U) * to_prolate(rhs)
            equal(signed + poly(signed.to_expr().subs({x: u, u: x})), Z)
    print("PASS 5 self-dual maps and 25 independent W-bar inversions at W^0,W^1,W^2")


def legendre_product(a, b):
    return axis_transform(
        {
            (i, 0): c
            for i, _, c in terms(poly(sr.legendre_p(a, x) * sr.legendre_p(b, x)))
        },
        0,
        0,
    )


def check_ordered_channels():
    sectors = [
        (2, 2, 2, 2),
        (2, 2, 3, 3),
        (2, 3, 2, 3),
        (2, 2, 2, 4),
        (2, 2, 4, 4),
        (3, 3, 3, 3),
        (2, 3, 3, 4),
        (2, 3, 4, 5),
        (3, 4, 3, 4),
        (4, 4, 4, 4),
        (2, 2, 2, 6),
        (3, 4, 5, 12),
    ]
    for a, b, c, d in sectors:
        h, k = legendre_product(a, b), legendre_product(c, d)
        kernel = mhv_channels((a, b, c, d))
        assert (
            sum(
                v
                * h.get((j, 0), 0)
                * k.get((j, 0), 0)
                / (basis_lead(j, 0) ** 2 * (2 * j + 1))
                for j, v in kernel.items()
            )
            == 0
        )
        if d == a + b + c:
            assert h[a + b, 0] * k[a + b, 0] and kernel == {a + b: 0}
    print(
        "PASS ten native ordered coaxial sectors and two nonzero-overlap stretched tests"
    )


def spectral_polys(lam, mixed):
    a, b, c, d, e = (
        (-2356, 13632, 12312, -5664, 19224)
        if mixed
        else (5204, -4008, 17352, 6936, -5976)
    )
    return (
        ((((75 * lam - 499) * lam + a) * lam + b) * lam + c) * lam - 4320,
        (((5 * lam - 4) * lam + d) * lam + e) * lam + 34560,
    )


def norm(n):
    return Q(
        2 ** (2 * n + 1) * factorial(n) ** 2 * factorial(n - 2) * factorial(n + 2),
        (2 * n + 1) * factorial(2 * n) ** 2,
    )


def angular(n, z):
    l = n * (n + 1)
    t = Q(l - 3 * z, 4 * l - 3)
    h = Q(
        3 * (35 * z * z - 5 * (6 * l - 5) * z + 3 * l * (l - 2)),
        4 * (4 * l - 15) * (4 * l - 3),
    )
    alpha = lambda k: Q(k * k - z, 4 * k * k - 1)
    q = {0: Q(1, 5), 2: 2 * t / 7, 4: 18 * h / 35}
    p = {
        n - 2: Q(9, 4) * alpha(n) * alpha(n - 1),
        n: t * t,
        n + 2: Q(9, 4) * alpha(n + 1) * alpha(n + 2),
    }
    o = {n - 1: 9 * z * alpha(n), n + 1: 9 * z * alpha(n + 1)}
    return q, p, o


def components(n, z, mixed):
    q, p, o = angular(n, z)
    a = radial_channels((2, 2, n, n))
    c = radial_channels((2, n, 2, n))
    dotprod = lambda a, w: sum((v * w.get(j, 0) for j, v in a.items()), Q(0))
    ta = [
        dotprod(a[0], q),
        sum(dotprod(e, p) for e in a[1:]),
        sum(dotprod(e, o) for e in a[1:]),
    ]
    tc = [dotprod(c[0], p), dotprod(c[1], q) + dotprod(c[2], p), -dotprod(c[2], o)]
    s = -1 if mixed else 1
    return tuple(-(2 * s * x + 4 * y) / 32 for x, y in zip(ta, tc))


def axial_kernel(n, j, s):
    # Divided by N_n and by the positive oriented angular weight O_j.
    l, jj = n * (n + 1), j * (j + 1)
    beta = lambda k: (k * k - 4) / (4 * k * k - 1)
    v, w = beta(n), beta(n + 1)
    aa = (-2 * (jj + n - 4), -2 * v * (jj - n - 5))
    b = (
        2 * ((l - jj) / (l - 2) * (n + 2) - 4),
        2 * v * (-(l - jj) / (l - 2) * (n - 1) - 4),
    )
    g = ((w * (beta(n + 2) + w - 1), w), (w, (v + beta(n - 1) - 1) / v))
    return sum(
        (b[i] - s * aa[i]) * g[i][k] * aa[k] for i in range(2) for k in range(2)
    ) / (8 * jj * (jj - 2))


def positive_on_ray(expr):
    f = expr.to_rational_polynomial([x])
    for p in (f.numerator, f.denominator):
        coeff = {i: c for i, _, c in terms(poly(p.to_expr()))}
        assert coeff[0] > 0 and all(c > 0 for c in coeff.values()), coeff


def angular_squares(n, mixed):
    # Derive the two operator weights from integrated J=2,4 moments, not from
    # the diagonal spectrum. J=0 is fixed by the independent Weyl null theorem.
    l = n * (n + 1)
    d = (4 * l - 15) * (4 * l - 3)
    a, b, c, e = (4188, -7704, -5664, 19224) if mixed else (-3372, 7416, 6936, -5976)
    h2 = -2 * ((((165 * l - 818) * l + a) * l + b) * l - 23760) / (l * d)
    h4 = (
        -8
        * ((((5 * l - 4) * l + c) * l + e) * l + 34560)
        / (27 * l * (l - 2) * (4 * l - 3))
    )
    first = -3 * h2 / (28 * (4 * l - 3)) - 27 * (6 * l - 5) * h4 / (112 * d)
    top = first * (4 * (n + 1) ** 2 - 1) / (9 * (n + 1) ** 2)
    rotation = 27 * h4 / (16 * d) + first / (n + 1) ** 2
    return top, rotation


def check_spectrum():
    ell, z = x + 3, u
    lam = ell * (ell + 1)
    d = (4 * lam - 15) * (4 * lam - 3)
    t = (lam - 3 * z) / (4 * lam - 3)
    h = 3 * (35 * z * z - 5 * (6 * lam - 5) * z + 3 * lam * (lam - 2)) / (4 * d)
    isolated = (
        945 * (lam - 2) / (2 * d) * 2 * t / 7 - 350 / (3 * (4 * lam - 3)) * 18 * h / 35
    )
    rational_identity(isolated - 315 * z * (3 * lam - 1 - 5 * z) / (d * (4 * lam - 3)))
    rational_identity(3 * lam - 1 - 5 * ell**2 + (2 * ell - 1) * (ell - 1))
    chiral = mhv_channels((2, 2, 3, 3))
    assert [
        sum(v * angular(3, m * m)[0].get(j, 0) for j, v in chiral.items()) / norm(3)
        for m in range(4)
    ] == [0, Q(14, 99), Q(28, 99), -Q(14, 33)]
    for mixed in (False, True):
        s = -1 if mixed else 1
        p, r = spectral_polys(x + 12, mixed)
        for end in (p, p - (x + 12) * r):
            positive_on_ray(end)
        ell = x + 3
        top, rotation = angular_squares(ell, mixed)
        positive_on_ray(top)
        lam = ell * (ell + 1)
        p_all, r_all = spectral_polys(lam, mixed)
        den = 2 * lam * (lam - 2) * (4 * lam - 15) * (4 * lam - 3) ** 2
        dplus = 4 * (ell + 1) ** 2 - 1
        rational_identity(top * 9 * (ell + 1) ** 2 / dplus - p_all / den)
        rational_identity(rotation - 9 * top / dplus + r_all / den)
        if not mixed:
            rational_identity(rotation.subs({x: 0}))
        positive_on_ray(rotation if mixed else rotation / x)
        for j in (ell - 1, ell + 1):
            positive_on_ray(s * axial_kernel(ell, j, s))
        for n in range(2, 11):
            l, ns = n * (n + 1), norm(n)
            p, r = spectral_polys(l, mixed)
            for m in range(n + 1):
                z = m * m
                wr = (
                    (Q(64 * z * (4 * z - 1), 945) if mixed else Q(0))
                    if n == 2
                    else (
                        ns
                        * z
                        * (p - z * r)
                        / (2 * l * (l - 2) * (4 * l - 15) * (4 * l - 3) ** 2)
                    )
                )
                direct, polar, axial = components(n, z, mixed)
                assert direct + polar + axial == wr, (n, m, mixed)
                if n >= 3:
                    _, _, o = angular(n, z)
                    assert axial == ns * sum(
                        v * axial_kernel(Q(n), Q(j), s) for j, v in o.items()
                    )
                    top, rotation = angular_squares(Q(n), mixed)
                    assert wr == ns * (top * o[n + 1] + rotation * z * z)
                    assert not m or (wr > 0 and s * axial > 0)
                else:
                    assert axial == (-Q(16 * z * (9 - z), 735) if mixed else 0)
        assert components(3, 0, mixed) == (
            (-1 if mixed else 1) * Q(306304 if mixed else 50816, 4764375),
            (1 if mixed else -1) * Q(306304 if mixed else 50816, 4764375),
            0,
        )
    assert components(2, 1, True) == (Q(-256, 147), Q(4672, 2205), Q(-128, 735))
    assert components(2, 1, False) == (Q(-64, 245), Q(64, 245), 0)
    print(
        "PASS 126 full native splits; indefinite chiral block, signed axial terms and positive integrated angular squares"
    )


def main():
    check_field_jets()
    check_lax_identities()
    check_dressing()
    check_series()
    check_weyl_jets()
    check_coaxial_inverse()
    check_ordered_channels()
    check_spectrum()


if __name__ == "__main__":
    main()
