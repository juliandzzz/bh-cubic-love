"""Check the balanced Toda Hessian against exact reference rows and rank families.

The radial certificate uses the Toda vertices, not the real-field quartic kernels.
The real-field calculation supplies comparison values; the shared Racah weights
only change angular basis. Run with the SymRS Python environment and ``-B``.
"""

import sys
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, prod
from pathlib import Path
from typing import NamedTuple

import sympy as sp
import symrs as sr
from sympy.polys.rings import ring

from sec5_infinite_families import ELL, crossed_weight

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from general_multipole import complex_channels, crossing, spins
from multipole_families import complex_family_channels
from toda_mhv import _leg, _source, mhv_channels, radial_channels

ROWS = (
    (2, 2, 2, 2),
    (2, 2, 2, 4),
    (2, 2, 3, 3),
    (2, 3, 2, 3),
    (2, 2, 2, 6),
    (2, 2, 3, 5),
    (2, 2, 4, 4),
    (2, 3, 3, 4),
    (3, 3, 3, 3),
    (2, 3, 4, 5),
)
WITNESSES = (
    ((2, 2, 2, 2), 1, (0, -2048, 2048), 945),
    ((2, 2, 2, 6), 4, (262144, -131072, -131072), 297297),
    ((2, 3, 3, 4), 1, (-622592, 977920, -355328), 1576575),
    ((2, 3, 4, 5), 1, (-598016, 2572288, -1974272), 6621615),
)
SYMBOLIC_LOW = 12


def main():
    check_affine_hessian()
    print(
        "PASS SymRS algebraic Ernst elimination and off-shell Hessian identity",
        flush=True,
    )
    check_constraints()
    print(
        "PASS SymRS Schwarzschild linear equations and mixed affine constraints",
        flush=True,
    )
    check_catalog()
    check_electric_misalignment()
    check_rank_intervals()
    for delta in (0, 2):
        check_symbolic_family(delta)


def check_affine_hessian():
    zero = sr.integer(0)
    a, m, p = (sr.Symbol(name) for name in ("a", "m", "p"))
    auxiliary = 2 * p**2 - (4 * a - 2 * m) * p + 2 * a**2
    p_star = a - m / 2
    sr_zero(sr.diff(auxiliary, p).subs({p: p_star}), "auxiliary equation")
    sr_zero(
        auxiliary - 2 * (p - p_star) ** 2 - (2 * a * m - m**2 / 2), "lapse elimination"
    )

    x, y, z, eta, shear_sq = (sr.Symbol(name) for name in ("x", "y", "z", "eta", "s2"))
    variables = (x, y, z)
    origin = dict.fromkeys(variables, zero)
    f, lam, psi, by, bz = (jet(name, variables) for name in ("f", "l", "t", "by", "bz"))
    metric = 1 - (y + sr.rational(1, 3)) ** 2

    def dx(v):
        return sr.diff(v, x)

    def divergence(u, v):
        return sr.diff(u, y) + sr.diff(v, z)

    def laplacian(v):
        return divergence(metric * sr.diff(v, y), sr.diff(v, z) / metric)

    def b_dot_d(v):
        return by * sr.diff(v, y) + bz * sr.diff(v, z)

    def at_base(v):
        return sr.expand(v.subs(origin))

    # Unit sphere in (cos theta, phi), where the volume density in these coordinates is one.
    # Keep F off the Toda equation: its residual must multiply lambda^2/2.
    lap_log_f = divergence(metric * sr.diff(f, y) / f, sr.diff(f, z) / (metric * f))
    h = f * (1 + eta * psi + eta**2 * psi**2 / 2)
    n = 1 + eta * lam + eta**2 * lam**2 / 2
    inv_n = 1 - eta * lam + eta**2 * lam**2 / 2
    mv = eta * dx(lam) - eta**2 * b_dot_d(lam)
    density = at_base(
        n * (2 - lap_log_f - eta * laplacian(psi))
        + inv_n
        * (
            (dx(h) - eta * divergence(h * by, h * bz)) * mv
            - h * (mv**2 / 2 + eta**2 * shear_sq)
        )
    )
    coeff = sr.diff(sr.diff(density, eta), eta).subs({eta: zero}) / 2
    hessian = (
        dx(dx(f)) * lam**2
        - f * dx(lam) ** 2 / 2
        - f * shear_sq
        + f * b_dot_d(dx(lam))
        - dx(f) * b_dot_d(lam)
        - psi * (f * dx(dx(lam)) + laplacian(lam))
    )
    radial_boundary = dx(f * psi * dx(lam) - dx(f) * lam**2 / 2)
    angular_boundary = divergence(
        metric * (psi * sr.diff(lam, y) - lam * sr.diff(psi, y)) - f * by * dx(lam),
        (psi * sr.diff(lam, z) - lam * sr.diff(psi, z)) / metric - f * bz * dx(lam),
    )
    toda_residual = (2 - lap_log_f - dx(dx(f))) * lam**2 / 2
    sr_zero(
        coeff - at_base(hessian + radial_boundary + angular_boundary + toda_residual),
        "off-shell density to Hessian plus boundaries",
    )


def check_constraints():
    x = sr.Symbol("x")
    d = x**2 - 1

    def dx(p):
        return sr.diff(p, x)

    for n in range(2, 9):
        l = eigen(n)
        u, b, t = (to_symrs(p, x) for p in _leg(n))
        sr_zero(d * dx(dx(u)) - l * u, (n, "trace constraint"))
        sr_zero(d * (l - 2) * b - (d * dx(u) - dx(d) * u), (n, "vector constraint"))
        sr_zero(
            2 * dx(dx(d)) * u
            + dx(d * dx(u))
            - l * (dx(d * b) + dx(d) * b)
            - dx(dx(d * t))
            + l * t,
            (n, "lapse equation"),
        )

    # Polar and axial examples, including both singular vector blocks J=0,1.
    for a, c, j in ((2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 3, 1), (2, 3, 2), (3, 4, 7)):
        source = _source(a, c, j)
        area, u, b = (to_symrs(p, x) for p in (source.area, source.lapse, source.shift))
        leg_lapse, leg_shift, _ = (to_symrs(p, x) for p in source.leg)
        l = eigen(j)
        axial = (a + c + j) % 2
        g = sr.integer(eigen(c) + l - eigen(a)) / 2
        h = g * (g - 1) - sr.integer(eigen(c) * l) / 2
        if axial:
            g, h = 1, g - 1
        vector = (
            g * (area * dx(leg_lapse) - dx(area) * leg_lapse) - 2 * area * leg_shift * h
        )
        sr_zero(
            d * l * (l - 2) * b - vector - l * (d * dx(u) - dx(d) * u),
            (a, c, j, "mixed vector"),
        )
        if axial:
            sr_zero(u, (a, c, j, "axial lapse"))
        else:
            sr_zero(
                d * dx(dx(u)) - l * u + area * dx(dx(leg_lapse)),
                (a, c, j, "polar lapse"),
            )
            for endpoint in (-1, 1):
                sr_zero(u.subs({x: sr.integer(endpoint)}), (a, c, j, endpoint))


def check_catalog():
    count = 0
    for ranks in ROWS:
        actual = mhv_channels(ranks)
        assert tuple(actual) == tuple(spins(ranks)), ranks
        assert actual == complex_channels(ranks), (
            ranks,
            actual,
            complex_channels(ranks),
        )
        count += len(actual)
        print(
            f"PASS {row_label(ranks)}: "
            + ", ".join(f"J={j}: {v}" for j, v in actual.items()),
            flush=True,
        )
    print(
        f"PASS {len(ROWS)} catalog rows / {count} spins (including odd J)", flush=True
    )

    for ranks, j, numerators, denominator in WITNESSES:
        terms = tuple(
            sum(crossing(ranks, k, j, p) * value for k, value in radial.items())
            for p, radial in enumerate(radial_channels(ranks))
        )
        assert terms == tuple(Fraction(n, denominator) for n in numerators), (
            ranks,
            j,
            terms,
        )
        assert sum(terms) == 0 and any(terms), (ranks, j, terms)
        print(
            f"PASS cancellation {row_label(ranks)} J={j}: {numerators}/{denominator}",
            flush=True,
        )


def check_electric_misalignment():
    ranks = (2, 2, 3, 3)
    aligned = mhv_channels(ranks)
    crossed = mhv_channels((2, 3, 2, 3))
    for j in (0, 2, 4):
        x2, x4 = (crossing(ranks, n, j, 1) for n in (2, 4))
        assert aligned[j] == 2 * (Fraction(8, 891) * x2 - Fraction(16, 4455) * x4)
        opposite = sum(crossing(ranks, n, j, 1) * k for n, k in crossed.items())
        assert 2 * aligned[j] + opposite == 2 * Fraction(784, 22275) * x4
    print("PASS pure-electric 2233 crossed spin-two cancellation", flush=True)


def check_rank_intervals():
    for ell in (*range(2, 13), 17):
        for delta in (0, 1, 2):
            ranks = (2, 2, ell, ell + delta)
            actual = mhv_channels(ranks)
            assert actual == complex_family_channels(ell, delta), (ranks, actual)
            if delta == 1:
                assert radial_channels(ranks) == ({}, {}, {}), ranks
    print(
        "PASS exact Toda/closed-form comparison for ell=2..12,17; delta=0,1,2",
        flush=True,
    )


def check_symbolic_family(delta):
    """For all ell >= SYMBOLIC_LOW, contract the finite-band Toda vertices."""
    js = range(0 if delta == 0 else 2, 5)
    offsets = range(-2 if delta == 0 else 0, 3)
    direct = {j: symbolic_direct(delta, j) for j in js}
    mixed = {k: symbolic_exchange(delta, k) for k in offsets}
    check_radial_specializations(delta, direct, mixed)

    # The vertices strip c_ell*c_(ell+delta), where T_n=c_n D P_n″.
    # Restore their normalization using N_n/c_n^2=2 L_n(L_n-2)/(2n+1).
    high = ELL + delta
    l = eigen(high)
    inverse_scale_ratio = (
        (2 * ELL + 1) * (2 * ELL + 3) / (ELL * (ELL - 1)) if delta else 1
    )
    to_norm = inverse_scale_ratio * (2 * high + 1) / (2 * l * (l - 2))
    divisor = 32 if delta == 0 else 16
    if delta:
        y = ELL * (ELL + 3)
        expected = {2: 210 / (4 * y - 7), 3: 0, 4: -70 / y}
    else:
        expected = {
            0: 0,
            1: 0,
            2: 945 * (l - 2) / (2 * (4 * l - 15) * (4 * l - 3)),
            3: 0,
            4: -350 / (3 * (4 * l - 3)),
        }
    actual = {}
    for j in js:
        # Swapping the two identical W_2 legs multiplies the angular crossing by (-1)^J.
        crossed = (
            (1 + (-1) ** j)
            * sum(
                crossed_weight(delta, j, k) * FIELD.to_sympy(mixed[k]) for k in offsets
            )
            if j % 2 == 0
            else 0
        )
        actual[j] = sp.factor(
            -(FIELD.to_sympy(direct[j]) + crossed) * to_norm / divisor
        )
        assert sp.cancel(actual[j] - expected[j]) == 0, (
            delta,
            j,
            actual[j],
            expected[j],
        )
    if delta:
        weights = {1: 35 / (y * (4 * y - 7))}
    else:
        d = 2 * (4 * l - 15) * (4 * l - 3)
        weights = {-1: 35 * (ELL + 2) / d, 1: -35 * (ELL - 1) / d}
    for j in js:
        if j % 2 == 0:
            effective = sum(crossed_weight(delta, j, k) * c for k, c in weights.items())
            assert sp.cancel(2 * effective - actual[j]) == 0, (delta, j)
    normalization = "N_(ell+2)" if delta else "N_ell"
    print(
        f"PASS symbolic Toda family (delta={delta}, ell>={SYMBOLIC_LOW}): "
        f"K_J/{normalization} = {actual}",
        flush=True,
    )


def check_radial_specializations(delta, direct, mixed):
    # Unit normalization and vertex-by-vertex agreement, before angular recombination.
    for ell in (SYMBOLIC_LOW, SYMBOLIC_LOW + 3):
        ranks = (2, 2, ell, ell + delta)
        radial_direct, radial_mixed, radial_swapped = radial_channels(ranks)
        scale = lead_scale(ell) * lead_scale(ell + delta)
        assert radial_mixed == radial_swapped, ranks
        for j, value in direct.items():
            actual = scale * FIELD.to_sympy(value).subs(ELL, ell)
            assert actual == radial_direct[j], (ranks, j, actual, radial_direct[j])
        for k, value in mixed.items():
            actual = scale * FIELD.to_sympy(value).subs(ELL, ell)
            assert actual == radial_mixed[ell + k], (
                ranks,
                ell + k,
                actual,
                radial_mixed[ell + k],
            )


# Treat x, P_(ell+k), and P′_(ell+k) as polynomial generators; coefficients lie in Q(ell).
# All family vertices contain precisely two high profiles and a common factor D=x^2-1.
FIELD = sp.QQ.frac_field(ELL)
(N,) = FIELD.gens
MODES = tuple(range(-1, 4))
SLOTS = tuple(product((False, True), MODES))
RING, X, *BASIS = ring(["x", *(f"p{i}" for i in range(len(SLOTS)))], FIELD)
PROFILES = dict(zip(SLOTS, BASIS, strict=True))
D = X**2 - 1


class Leg(NamedTuple):
    lapse_over_d: object
    lapse_derivative: object
    lapse_second: object
    shift: object
    trace: object


class Mixed(NamedTuple):
    lapse_over_d: object
    lapse_derivative: object
    lapse_second: object
    shift: object


def symbolic_direct(delta, j):
    if not j or j % 2:
        return FIELD.zero
    # The source divided by D is -4 L_j x^2; x^2= P′_1/5 + 2 P′_3/15.
    l = eigen(j)
    s = (
        -4
        * l
        * (RING.one * FIELD(1) / (5 * (2 - l)) + (15 * X**2 - 3) / (15 * (12 - l)))
    )
    a = D * s
    u, v = leg(0), leg(delta)
    g, h = hess(N, N + delta, j)
    value = (
        2 * a.diff(X).diff(X) * D * u.lapse_over_d * v.lapse_over_d
        - s * u.lapse_derivative * v.lapse_derivative
        - 2 * h * s * u.shift * v.shift
        + g * (u.shift * current_over_d(s, v) + v.shift * current_over_d(s, u))
        - s * (u.trace * v.lapse_second + v.trace * u.lapse_second)
    )
    return integrate_weighted(value)


def symbolic_exchange(delta, k):
    j = N + k
    l = eigen(j)
    polar = k % 2 == 0
    u, v = leg(0), leg(delta)
    a = mixed_leg(0, j, polar, u)
    b = mixed_leg(delta, j, polar, v)
    value = l * (l - 2) * a.shift * b.shift
    if polar:
        s = -2 * X

        def linear(n, tide, test):
            g, _ = hess(N + n, j, 2)
            return (
                2 * (D * s).diff(X).diff(X) * D * tide.lapse_over_d * test.lapse_over_d
                - s * tide.lapse_derivative * test.lapse_derivative
                + g * tide.shift * current_over_d(s, test)
                - s * tide.trace * test.lapse_second
            )

        value += (
            linear(0, u, b)
            + linear(delta, v, a)
            + 4 * D * a.lapse_over_d * b.lapse_over_d
            - a.lapse_derivative * b.lapse_derivative
        )
    return integrate_weighted(value)


def leg(offset):
    n = N + offset
    l = eigen(n)
    p, dp = PROFILES[False, offset], PROFILES[True, offset]
    tide = l * p - 2 * X * dp
    z = -(l - 2)
    return Leg(z * dp, z * l * p, z * l * dp, -tide, -2 * dp - 2 * X * tide)


def mixed_leg(offset, j, polar, tide):
    n = N + offset
    l = eigen(j)
    u = du = ddu = RING.zero
    g, h = hess(n, j, 2)
    if polar:
        # The polar source divided by D is 2x lambda″. Use xP′_n only once,
        # then invert on D P′_(n±1), whose eigenvalue is L_(n±1).
        strength = -2 * eigen(n) * (eigen(n) - 2)
        for sign, step in ((1, n / (2 * n + 1)), (-1, (n + 1) / (2 * n + 1))):
            mode_p = PROFILES[False, offset + sign]
            mode_dp = PROFILES[True, offset + sign]
            mode_l = eigen(n + sign)
            coef = strength * step / (mode_l - l)
            u += coef * mode_dp
            du += coef * mode_l * mode_p
            ddu += coef * mode_l * mode_dp
    else:
        g, h = 1, g - 1
    s = -2 * X
    shift = (
        g * current_over_d(s, tide) - 2 * h * s * tide.shift + l * (du - 2 * X * u)
    ) / (l * (l - 2))
    return Mixed(u, du, ddu, shift)


def current_over_d(s, leg):
    """(A lambda′ - A′ lambda)/D, with A=D s and lambda=D u."""
    return (
        s * (leg.lapse_derivative - 2 * X * leg.lapse_over_d)
        - D * s.diff(X) * leg.lapse_over_d
    )


def integrate_weighted(poly):
    total = FIELD.zero
    for (power, *exponents), coef in poly.items():
        slots = [
            slot
            for slot, multiplicity in zip(SLOTS, exponents, strict=True)
            for _ in range(multiplicity)
        ]
        a, b = slots
        total += coef * weighted_moment(power, *sorted((a, b)))
    return total


@cache
def weighted_moment(power, a, b):
    da, i = a
    db, j = b
    norm = 2 / (2 * (N + i) + 1)
    if da and db:
        return -eigen(N + i) * norm * x_steps(j, power, True).get(i, FIELD.zero)
    if db:
        # D P′_n = n(x P_n - P_(n-1)); note the sign for D=x^2-1.
        return (
            (N + j)
            * norm
            * (
                x_steps(j, power + 1, False).get(i, FIELD.zero)
                - x_steps(j - 1, power, False).get(i, FIELD.zero)
            )
        )
    return norm * (
        x_steps(j, power + 2, False).get(i, FIELD.zero)
        - x_steps(j, power, False).get(i, FIELD.zero)
    )


@cache
def x_steps(offset, power, derivative):
    if not power:
        return {offset: FIELD.one}
    result = {}
    for k, coef in x_steps(offset, power - 1, derivative).items():
        assert SYMBOLIC_LOW + k - 1 >= 0, (offset, power, k)
        n = N + k
        up, down = (n, n + 1) if derivative else (n + 1, n)
        result[k + 1] = result.get(k + 1, FIELD.zero) + coef * up / (2 * n + 1)
        result[k - 1] = result.get(k - 1, FIELD.zero) + coef * down / (2 * n + 1)
    return result


def eigen(n):
    return n * (n + 1)


def hess(a, b, j):
    g = (eigen(a) + eigen(b) - eigen(j)) / 2
    return g, g * (g - 1) - eigen(a) * eigen(b) / 2


def lead_scale(n):
    return Fraction(2**n * factorial(n) * factorial(n - 2), factorial(2 * n))


def sr_zero(expr, label):
    residual = sr.cancel(sr.expand(expr))
    unwrapped = residual.without_conditions() if hasattr(residual, "without_conditions") else residual
    assert unwrapped == sr.integer(0), (label, residual)


def jet(name, variables):
    """Independent Taylor coefficients suffice for a local second-order identity."""
    return sum(
        sr.Symbol(name + "_" + "".join(map(str, degrees)))
        * prod(v**n for v, n in zip(variables, degrees, strict=True) if n)
        for degrees in product(range(3), repeat=len(variables))
        if sum(degrees) <= 2
    )


def to_symrs(poly, x):
    return sum(
        (
            sr.rational(int(c.numerator), int(c.denominator)) * x**n
            for (n,), c in poly.items()
        ),
        sr.integer(0),
    )


def row_label(ranks):
    a, b, c, d = ranks
    return f"{a}{b}|{c}{d}"


if __name__ == "__main__":
    main()
