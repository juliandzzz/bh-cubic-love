"""Exact SymRS checks for the self-dual Schwarzschild Toda proof."""

from itertools import combinations, product
from math import comb, factorial, prod

import symrs as sr

Z = sr.integer(0)
O = sr.integer(1)
X, H, Y, EPS = (sr.Symbol(s) for s in ("x", "h", "y", "eps"))


def main():
    checks = (
        ("Gram determinant Toda identity, N=2..5", check_gram_toda),
        ("Discrete spectrum and continuum limit, d=0..5", check_radial),
        ("Gram extraction at orders 2 and 3, and continuum limit", check_extraction),
        ("Exact three-dimensional Einstein–Ernst truncation", check_einstein_ernst),
        ("Orthonormal Cartan curvature and fixed-chirality Weyl matrix", check_weyl),
    )
    for description, check in checks:
        check()
        print(f"PASS {description}", flush=True)
    print(f"{len(checks)}/{len(checks)} checks passed; zero failures.")


def zero(expr):
    assert sr.cancel(sr.expand(expr), conditions=False) == Z, expr


def diff(expr, v, n=1):
    return expr.diff(v, n)


def coeff(expr, v, n):
    return sr.expand(diff(expr, v, n).subs({v: Z}) / factorial(n))


def check_gram_toda():
    # The unnormalized monomial curve has Hermitian metric D=diag(binomial).
    # H=D+eps u u† with u_r=r+1 is positive near zero and not diagonal.
    # Its rank-one perturbation makes every restricted determinant affine in eps.
    z, zb = sr.Symbol("z"), sr.Symbol("zb")
    for n in range(2, 6):
        taus = [O]
        for j in range(1, n + 1):
            inds = list(combinations(range(n), j))
            minors = [jet_minor(ii, z) for ii in inds]
            minors_bar = [jet_minor(ii, zb) for ii in inds]
            tau = Z
            for i, ii in enumerate(inds):
                for k, kk in enumerate(inds):
                    det = O * prod(comb(n - 1, r) for r in ii) if ii == kk else Z
                    for a, r in enumerate(ii):
                        for b, t in enumerate(kk):
                            rows = ii[:a] + ii[a + 1 :]
                            if rows == kk[:b] + kk[b + 1 :]:
                                det += (
                                    EPS
                                    * (-1) ** (a + b)
                                    * (r + 1)
                                    * (t + 1)
                                    * prod(comb(n - 1, v) for v in rows)
                                )
                    tau += minors[i] * det * minors_bar[k]
            taus.append(sr.expand(tau))
        for j in range(1, n + 1):
            t = taus[j]
            rhs = taus[j - 1] * taus[j + 1] if j < n else Z
            zero(t * diff(diff(t, z), zb) - diff(t, z) * diff(t, zb) - rhs)
        q = (O + z * zb) ** 2
        # Δ log(1+z zbar)=1. The log-a identity follows by combining the
        # independently checked bilinear identities with coefficients (1,-2,1).
        b = O + z * zb
        zero(q * (b * diff(diff(b, z), zb) - diff(b, z) * diff(b, zb)) - b**2)
        for j in range(1, n):
            t = taus[j].subs({EPS: Z})
            zero(
                q * (t * diff(diff(t, z), zb) - diff(t, z) * diff(t, zb))
                - j * (n - j) * t**2
            )
        zero(taus[n].subs({EPS: Z}) - gram_background(n, n))


def jet_minor(indices, variable):
    return prod(b - a for a, b in combinations(indices, 2)) * variable ** (
        sum(indices) - len(indices) * (len(indices) - 1) // 2
    )


def gram_background(n, j):
    return prod(comb(n - 1, r) * factorial(r) ** 2 for r in range(j))


def radial(p, h):
    g = (O - X**2) * p
    if h == Z:
        return sr.expand(diff(g, X, 2))
    # The inputs here have degree at most five; g has degree at most seven.
    return sr.expand(
        sum(
            sr.rational(2, factorial(k)) * h ** (k - 2) * diff(g, X, k)
            for k in (2, 4, 6)
        )
    )


def eigenpolynomials(max_degree, h):
    ps = []
    for d in range(max_degree + 1):
        p = X**d
        eigenvalue = -(d + 1) * (d + 2)
        for k in range(d - 1, -1, -1):
            c = coeff(radial(p, h) - eigenvalue * p, X, k)
            p = sr.expand(p + c * X**k / (eigenvalue + (k + 1) * (k + 2)))
        ps.append(p)
    return ps


def legendre(l, var):
    return sr.expand(diff((var**2 - O) ** l, var, l) / (2**l * factorial(l)))


def check_radial():
    for d, p in enumerate(eigenpolynomials(5, H)):
        g = (O - X**2) * p
        zero(g.subs({X: X + H}) - 2 * g + g.subs({X: X - H}) - H**2 * radial(p, H))
        zero(radial(p, H) + (d + 1) * (d + 2) * p)
        zero(p.subs({H: -H}) - p)
        dp = diff(legendre(d + 1, X), X)
        zero(p.subs({H: Z}) * coeff(dp, X, d) - dp)


def check_extraction():
    # Axisymmetric quadrupolar K1=x P2(1-2y); keep h indeterminate until
    # the Gram comparison. Invert nonresonant radial modes independently.
    p = eigenpolynomials(3, H)
    basis = [sr.expand(legendre(l, Y).subs({Y: O - 2 * Y})) for l in range(7)]
    k1 = X * basis[2]
    k2 = solve_toda_order(-(k1**2) / 2, p, basis)
    k3 = solve_toda_order(-k1 * k2 + k1**3 / 3, p, basis)
    assert k2 != Z and k3 != Z
    # The raw response power in tilde-w need not be a Love coefficient.
    k2l2 = expand_in(k2.subs({H: Z}), basis, Y)[2]
    zero(k2l2 - sr.rational(2, 7) * (-(X**2) / 2 + sr.rational(1, 4)))
    forced = (
        (O - X**2) ** 2
        / (2 * X**2)
        * (-diff(k2l2, X) + sr.rational(2, 7) * (X + (X**2 - O) / (2 * X)))
    )
    zero(sr.cancel(X**3 * forced).subs({X: Z}) + sr.rational(1, 14))
    for k, source in ((k2, -(k1**2) / 2), (k3, -k1 * k2 + k1**3 / 3)):
        zero(radial(k, H) - angular(k + source))
        zero(radial(k.subs({H: Z}), Z) - angular((k + source).subs({H: Z})))
    for n in (7, 8, 9):
        check_gram_extraction(n, (k1, k2, k3), basis)


def angular(expr):
    return sr.expand(diff(Y * (O - Y) * diff(expr, Y), Y))


def expand_in(expr, basis, var):
    remaining = sr.expand(expr)
    result = [Z] * len(basis)
    for d in range(len(basis) - 1, -1, -1):
        value = result[d] = sr.expand(
            coeff(remaining, var, d) / coeff(basis[d], var, d)
        )
        remaining = sr.expand(remaining - value * basis[d])
    zero(remaining)
    return result


def solve_toda_order(source, radial_basis, angular_basis):
    result = Z
    for l, s_l in enumerate(expand_in(source, angular_basis, Y)):
        for d, sd in enumerate(expand_in(s_l, radial_basis, X)):
            eigenvalue = l * (l + 1) - (d + 1) * (d + 2)
            if eigenvalue == 0:
                zero(sd)
            else:
                result -= (
                    angular_basis[l] * radial_basis[d] * sd * l * (l + 1) / eigenvalue
                )
    return sr.expand(result)


def check_gram_extraction(n, k_orders, angular_basis):
    # Δ log(tau1/tau1^0)=(N-1)K_1 at the first node. Recover the three
    # diagonal matrix jets in the Bernstein basis, then compute all tau_j
    # independently by the Gram/Cauchy–Binet formula.
    h = sr.rational(2, n)

    def sample(p, j):
        return sr.expand(p.subs({H: h, X: -O + j * h}))

    logs = []
    for k in k_orders:
        cs = expand_in(sample(k, 1), angular_basis, Y)
        zero(cs[0])
        logs.append(
            sr.expand(
                -sum(
                    (n - 1) * cs[l] * angular_basis[l] / (l * (l + 1))
                    for l in range(1, len(cs))
                )
            )
        )
    a, b, c = logs
    t1_orders = (a, sr.expand(b + a**2 / 2), sr.expand(c + a * b + a**3 / 6))
    matrix = [
        [O]
        + [
            sr.expand(
                sum(
                    coeff(order, Y, k) * sr.rational(comb(r, k), comb(n - 1, k))
                    for k in range(r + 1)
                )
            )
            for order in t1_orders
        ]
        for r in range(n)
    ]
    taus = [[O, Z, Z, Z]]
    for j in range(1, n + 1):
        degrees = [[Z] * (j * (n - j) + 1) for _ in range(4)]
        for rr in combinations(range(n), j):
            jet_power = sum(rr) - j * (j - 1) // 2
            weight = (
                prod(comb(n - 1, r) for r in rr)
                * prod(b - a for a, b in combinations(rr, 2)) ** 2
            )
            series = [O, Z, Z, Z]
            for r in rr:
                series = series_mult(series, matrix[r])
            for k, sk in enumerate(series):
                degrees[k][jet_power] += weight * sk
        top = j * (n - j)
        taus.append(
            [
                sr.expand(
                    sum(c * Y**d * (O - Y) ** (top - d) for d, c in enumerate(cs))
                    / gram_background(n, j)
                )
                for cs in degrees
            ]
        )
        zero(taus[-1][0] - O)
    for j in range(1, n):
        lhs = series_mult(taus[j - 1], taus[j + 1])
        rhs = series_mult(
            series_mult(taus[j], taus[j]), [O] + [sample(k, j) for k in k_orders]
        )
        for a, b in zip(lhs, rhs, strict=True):
            zero(a - b)


def series_mult(a, b):
    return [sr.expand(sum(a[k] * b[n - k] for k in range(n + 1))) for n in range(4)]


def check_einstein_ernst():
    coords = tuple(sr.Symbol(f"z{i}") for i in range(3))
    g = sr.Symbol("g")
    dg = [sr.Symbol(f"g{i}") for i in range(3)]
    ddg = [[sr.Symbol(f"g{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)]

    # Christoffels of diag(1,g,g), with total derivatives on the metric jets.
    def d(expr, i):
        return diff(expr, g) * dg[i] + sum(
            diff(expr, dg[j]) * ddg[i][j] for j in range(3)
        )

    def metric_d(i, j, k):
        return dg[k] if i == j and i > 0 else Z

    def gamma(i, j, k):
        return (metric_d(i, j, k) + metric_d(i, k, j) - metric_d(j, k, i)) / (
            2 * (g if i else O)
        )

    q = dg[0] / (2 * g)
    for i, j in product(range(3), repeat=2):
        ricci = sum(
            d(gamma(k, i, j), k)
            - d(gamma(k, i, k), j)
            + sum(
                gamma(k, k, l) * gamma(l, i, j) - gamma(k, j, l) * gamma(l, i, k)
                for l in range(3)
            )
            for k in range(3)
        )
        if i == j == 0:
            expected = -2 * (d(q, 0) + q**2)
        elif min(i, j) == 0:
            expected = -d(q, max(i, j))
        elif i == j:
            expected = -(ddg[0][0] + sum(d(dg[k] / g, k) for k in (1, 2))) / 2
        else:
            expected = Z
        zero(ricci - expected)
        # w=-1/x and tilde_w=1/q-x: (dw*dtilde_w+sym)/(1-w*tilde_w)^2.
        dw = [O / X**2, Z, Z]
        dt = [-d(q, k) / q**2 - int(k == 0) for k in range(3)]
        stress = (dw[i] * dt[j] + dt[i] * dw[j]) * X**2 * q**2
        zero(stress - (expected if min(i, j) == 0 else Z))
    rho = 4 / (O + coords[1] ** 2 + coords[2] ** 2) ** 2
    zero(sum(diff(diff(rho, a) / rho, a) for a in coords[1:]) + 2 * rho)
    q, qx, qxx, F, dlq, grad_q2 = (
        sr.Symbol(v) for v in ("q", "qx", "qxx", "F", "dlq", "gradq2")
    )
    t = O / q - X
    zero(-2 / X**3 + 2 * q / X**2 + 2 * t / ((O + t / X) * X**4))
    tx = -qx / q**2 - O
    txx = -qxx / q**2 + 2 * qx**2 / q**3
    dlt = -dlq / q**2 + 2 * grad_q2 / q**3
    tlhs = txx + 2 * q * tx + dlt / F - 2 * q * (tx**2 + grad_q2 / (F * q**4))
    fxxx = F * (2 * qxx + 12 * q * qx + 8 * q**3)
    zero(tlhs + (fxxx + 2 * dlq) / (2 * F * q**2))


def check_weyl():
    # At a normal gamma frame, evaluate Ω^0_i=dω^0_i+ω^0_k∧ω^k_i.
    # Derivatives of the gamma connection occur only in Ω^i_j, not Ω^0_i.
    p = [sr.Symbol(f"p{i}") for i in range(3)]
    b = [sr.Symbol(f"b{i}") for i in range(3)]
    v2, a2 = (
        [[sr.Symbol(f"{v}{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)]
        for v in ("V", "A")
    )
    space = range(3)
    frame = range(4)
    p2, b2, pb = (
        sum(v * v for v in p),
        sum(v * v for v in b),
        sum(u * v for u, v in zip(p, b, strict=True)),
    )

    def eps(i, j, k):
        return (j - i) * (k - i) * (k - j) // 2

    def dtheta(i, j, k):
        if i == 0:
            if j == 0:
                return -p[k - 1] if k else Z
            if k == 0:
                return p[j - 1]
            return -2 * sum(eps(j - 1, k - 1, l) * b[l] for l in space)
        if j == 0 or k == 0:
            return Z
        return -p[j - 1] * int(i == k) + p[k - 1] * int(i == j)

    def mixed(i, k):
        return p[i] if k == 0 else -sum(eps(i, k - 1, l) * b[l] for l in space)

    def spatial(i, j, k):
        if k == 0:
            return -sum(eps(i, j, l) * b[l] for l in space)
        return -p[j] * int(k == i + 1) + p[i] * int(k == j + 1)

    def d_mixed(i, k, j):
        if j == 0:
            return Z
        l = j - 1
        if k == 0:
            return v2[i][l] / 2 - p[i] * p[l]
        return -sum(eps(i, k - 1, m) * (a2[m][l] / 2 - p[l] * b[m]) for m in space)

    def curvature(i, j, k):
        return (
            d_mixed(i, k, j)
            - d_mixed(i, j, k)
            + sum(mixed(i, l) * dtheta(l, j, k) for l in frame)
            + sum(
                mixed(l, j) * spatial(l, i, k) - mixed(l, k) * spatial(l, i, j)
                for l in space
            )
        )

    for i, j in product(space, repeat=2):
        electric = -curvature(i, 0, j + 1)
        magnetic = (
            -sum(
                eps(i, k, l) * curvature(j, k + 1, l + 1)
                for k, l in product(space, repeat=2)
            )
            / 2
        )
        zero(
            electric
            - (v2[i][j] / 2 + p[i] * p[j] - b[i] * b[j] + (b2 - p2) * int(i == j))
        )
        zero(
            magnetic
            - (
                a2[i][j] / 2
                + p[i] * b[j]
                + p[j] * b[i]
                + (2 * pb - sum(a2[k][k] for k in space) / 2) * int(i == j)
            )
        )
    # The vacuum twist equation Δa=2∇V·∇a/V sets tr(Hess a)=8 p·b.
    # In E−iB the dyads and trace terms combine into du⊗du and |du|².
    f, fx, mass = (sr.Symbol(v) for v in ("F", "Fx", "M"))
    u = (X - O) / (X + O)
    V = 2 * f / ((X + O) * ((X + O) * fx - 2 * f))
    electric_chiral = (
        diff(u, X, 2) / 2,
        diff(u, X) * fx / (4 * f) - diff(u, X) ** 2 / (4 * V),
    )
    for computed, expected in zip(electric_chiral, (-2, 1), strict=True):
        zero(computed / mass**2 - expected / (mass**2 * (X + O) ** 3))


if __name__ == "__main__":
    main()
