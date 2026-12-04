"""Exact Schwarzschild stationary cubic tidal response.

Radial kernels integrate rational polynomials on [-1, 1]. Angular channels
use Q_J = (4π)^(-1) ∫ V_12 P_J V_34, with V = fg (polar) or
ε^{AB} ∂_A f ∂_B g (axial). Tides enter Q_J as E_L n^L/l!, etc.
Public channel coefficients are rational in this convention: no π or
spherical-harmonic square roots are included in the radial brackets.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial, prod
from types import MappingProxyType

from sympy import QQ, I, Rational, simplify, sqrt
from sympy.physics.wigner import wigner_3j, wigner_6j
from sympy.polys.rings import ring

PAIRINGS = ((0, 1, 2, 3), (0, 2, 1, 3), (1, 2, 0, 3))
_R, _x = ring("x", QQ)
_D = _x**2 - 1


def spins(ranks):
    """Spins common to the ordered pairs (12|34)."""
    a, b, c, d = ranks
    return range(max(abs(a - b), abs(c - d)), min(a + b, c + d) + 1)


@cache
def radial_contact(kinds, ranks, j):
    """Contact assigned to (12|34); EEBB must be in species order EE|BB."""
    if j not in spins(ranks) or sum(ranks) % 2 or (ranks[0] + ranks[1] + j) % 2:
        return Fraction(0)
    a, b = ranks[:2]
    t, u, v, w = map(_tide, ranks)
    if kinds == "BBBB":
        return _integral(64 * t.exquo(_D) * u * v * w)
    if kinds == "EEEE":
        k = tuple(map(_linear_k, ranks[:3]))
        tides = (t, u, v)
        return _integral(
            w
            * sum(
                _D * (k[i] * k[h]).diff(_x) * tides[q].diff(_x)
                + 2 * _L(ranks[q]) * k[i] * k[h] * tides[q]
                for i, h, q, _ in PAIRINGS
            )
        )
    assert kinds == "EEBB"
    tp, up = t.diff(_x), u.diff(_x)
    return _integral(
        8
        * v
        * w
        * (
            _D * tp * up
            + _half(_L(a) + _L(b) - _L(j)) * t * u
            + _linear_k(a) * up
            + _linear_k(b) * tp
        )
    )


@cache
def radial_exchange(kinds, ranks, j):
    """Exchange on (12|34), in the paper’s oriented angular convention.

    EEEE is written as pair (1,2) sourcing response on leg 4. EEBB and
    BBEE use the electric pair to source the magnetic response.
    """
    if j not in spins(ranks) or sum(ranks) % 2 or kinds.count("B") % 2:
        return Fraction(0)
    a, b, c, d = ranks
    if kinds == "BBEE":
        return radial_exchange("EEBB", (c, d, a, b), j)
    axial = (a + b + j) % 2
    if kinds in ("EBEB", "EBBE", "BEEB", "BEBE"):
        if axial:
            return Fraction(0)
        eb = (a, b) if kinds[0] == "E" else (b, a)
        other = (c, d) if kinds[2] == "E" else (d, c)
        left, right = _mixed_source(*eb), _mixed_source(*other)
        return _integral(left * _green(j, right))
    if axial:
        # At J<2 there is no axial Wronskian source: triangle and parity
        # force equal ranks, for which the Wronskian vanishes.
        if j < 2 or a == b or (kinds != "EEEE" and c == d):
            return Fraction(0)
        if kinds == "EEEE":
            return _electric_axial(ranks, j)
        return _integral(
            _q(-4, _L(j) * (_L(j) - 2)) * _D * _wronskian(a, b) * _wronskian(c, d)
        )
    phi, h, k = _polar_pair(kinds[:2], a, b, j)
    if kinds == "EEEE":
        return _electric_exchange(phi, h, k, c, d, j)
    t, u = _tide(c), _tide(d)
    metric = k - h * _half(1)
    return _integral(
        _D * metric * t.diff(_x) * u.diff(_x)
        + 4 * metric * t.exquo(_D) * u
        + (8 * phi.diff(_x) + _q(_L(c) + _L(d) - _L(j), 4) * h) * t * u
    )


@cache
def radial_channels(kinds, ranks):
    """Three (spin, rational) maps in pairing order 12|34, 13|24, 23|14."""
    _validate(kinds, ranks)
    if sum(ranks) % 2 or kinds.count("B") % 2:
        return (MappingProxyType({}),) * 3
    maps = []
    for p in PAIRINGS:
        local = _permute(ranks, p)
        species = "".join(_permute(kinds, p))
        terms = {j: radial_exchange(species, local, j) for j in spins(local)}
        if species == "EEBB" or species == "BBEE":
            ordered = local if species == "EEBB" else local[2:] + local[:2]
            terms = {
                j: val + radial_contact("EEBB", ordered, j) for j, val in terms.items()
            }
        elif p == PAIRINGS[0] and species in ("EEEE", "BBBB"):
            terms = {
                j: val + radial_contact(species, local, j) for j, val in terms.items()
            }
        maps.append(MappingProxyType({j: val for j, val in terms.items() if val}))
    return tuple(maps)


@cache
def crossing(ranks, jprime, j, pairing=1):
    """Exact 6j crossing kernel X_{J',J} of Q_{J'}(pairing) into Q_J(12|34)."""
    a, b, c, d = ranks
    if pairing == 0:
        return Fraction(jprime == j)
    p = PAIRINGS[pairing]
    e, f, g, h = _permute(ranks, p)
    if j not in spins(ranks) or jprime not in spins((e, f, g, h)):
        return Fraction(0)
    ratio = (
        _reduced(e, f, jprime)
        * _reduced(g, h, jprime)
        / (_reduced(a, b, j) * _reduced(c, d, j))
    )
    if pairing == 1:
        phase, six = (-1) ** (b + c), wigner_6j(a, b, j, d, c, jprime)
    else:
        phase, six = (-1) ** (b + c + j), wigner_6j(b, a, j, d, c, jprime)
    return _fraction(simplify(phase * (2 * j + 1) * six * ratio))


@cache
def channels(kinds, ranks):
    """Immutable response brackets in the (12|34) basis, before EFT normalization."""
    direct, cross, other = radial_channels(kinds, ranks)
    if sum(ranks) % 2 or kinds.count("B") % 2:
        return MappingProxyType({})
    return MappingProxyType(
        {
            j: direct.get(j, Fraction(0))
            + sum(
                crossing(ranks, k, j, i) * v
                for i, terms in ((1, cross), (2, other))
                for k, v in terms.items()
            )
            for j in spins(ranks)
        }
    )


def wilson_channels(kinds, ranks):
    """Real-field Wilson coefficients of Q_J with the common M power removed."""
    norm = 2 * _multiplicities(kinds, ranks)
    return {j: v / norm for j, v in channels(kinds, ranks).items()}


def complex_channels(ranks):
    """Coefficients of Q_J(W1 W2|Wbar3 Wbar4) without assuming duality.

    Expansion uses E=(W+Wbar)/2, B=(W-Wbar)/(2i). Charge-imbalanced terms
    may be dropped only after independently establishing the Ward identities.
    Since B carries -i on W and +i on Wbar, two B slots on the same pair
    enter negatively and two B slots split across the pairs enter positively.
    """
    if sum(ranks) % 2:
        return {}
    weighted = [
        (1, "EEEE"),
        (1, "BBBB"),
        (-1, "BBEE"),
        (-1, "EEBB"),
        (1, "BEBE"),
        (1, "BEEB"),
        (1, "EBBE"),
        (1, "EBEB"),
    ]
    norm = 32 * _multiplicities("WWww", ranks)
    return {
        j: sum(sign * channels(kinds, ranks)[j] for sign, kinds in weighted) / norm
        for j in spins(ranks)
    }


@cache
def angular_overlap(ranks, ms, j):
    """Q_J of four unit-amplitude unnormalized solver harmonics."""
    if sum(ms) or j not in spins(ranks):
        return 0
    a, b, c, d = ranks
    ma, mb, mc, md = ms
    m = ma + mb
    if abs(m) > j:
        return 0
    return simplify(
        (-1 if m % 2 else 1)
        * _reduced(a, b, j)
        * _reduced(c, d, j)
        * wigner_3j(a, b, j, ma, mb, -m)
        * wigner_3j(c, d, j, mc, md, m)
        / prod(
            _harmonic_sign(mu) * sqrt(_harmonic_norm(l, mu))
            for l, mu in zip(ranks, ms, strict=True)
        )
    )


def obstruction(tides, l_out, kind_out, *, powers=(1, 1, 1)):
    """Exact (real, imaginary) projection in the direct solver convention."""
    assert sum(powers) == 3
    incoming = tuple(
        field for field, n in zip(tides, powers, strict=True) for _ in range(n)
    )
    m_out = sum(m for _, _, m in incoming)
    if abs(m_out) > l_out:
        return Fraction(0), Fraction(0)
    slots = (*incoming, (kind_out, l_out, -m_out))
    kinds, ranks, ms = zip(*slots, strict=True)
    result = sum(
        v * angular_overlap(ranks, ms, j)
        for j, v in channels("".join(kinds), ranks).items()
        if v
    )
    result *= _harmonic_norm(l_out, m_out) / prod(map(factorial, powers))
    real, imag = simplify(result).as_real_imag()
    return _fraction(real), _fraction(imag)


def _validate(kinds, ranks):
    if len(kinds) != 4 or set(kinds) - {"E", "B"} or len(ranks) != 4 or min(ranks) < 2:
        raise ValueError("four E/B tidal slots with integer ranks >= 2 are required")


def _permute(items, ordering):
    return tuple(items[i] for i in ordering)


def _multiplicities(kinds, ranks):
    return prod(factorial(n) for n in Counter(zip(kinds, ranks, strict=True)).values())


@cache
def _reduced(a, b, j):
    prefactor = sqrt((2 * a + 1) * (2 * b + 1) * (2 * j + 1))
    if (a + b + j) % 2:
        return -I * sqrt(_L(a) * _L(b)) * prefactor * wigner_3j(a, b, j, -1, 1, 0)
    return prefactor * wigner_3j(a, b, j, 0, 0, 0)


def _harmonic_norm(l, m):
    return Rational((2 * l + 1) * factorial(l - abs(m)), factorial(l + abs(m)))


def _harmonic_sign(m):
    return -1 if m > 0 and m % 2 else 1


def _fraction(value):
    num, den = value.as_numer_denom()
    assert num.is_Integer and den.is_Integer, value
    return Fraction(int(num), int(den))


def _q(n, d):
    return QQ(n, d)


def _half(n):
    return _q(n, 2)


def _L(l):
    return l * (l + 1)


def _integral(poly):
    value = sum((2 * c / (n + 1) for (n,), c in poly.items() if n % 2 == 0), QQ.zero)
    return Fraction(int(value.numerator), int(value.denominator))


def _primitive(poly):
    return _R.from_dict({(n + 1,): c / (n + 1) for (n,), c in poly.items()})


@cache
def _tide(l):
    # Monic version of (x²-1) P_l'' from the Legendre Rodrigues formula.
    terms = {
        (l - 2 - 2 * k,): _q(
            (-1) ** k * factorial(2 * l - 2 * k) * factorial(l) * factorial(l - 2),
            factorial(2 * l)
            * factorial(k)
            * factorial(l - k)
            * factorial(l - 2 - 2 * k),
        )
        for k in range(l // 2)
        if l - 2 - 2 * k >= 0
    }
    return _D * _R.from_dict(terms)


@cache
def _linear_k(l):
    kp = -4 * _tide(l).exquo(_D)
    return (4 * _x * kp + _D * kp.diff(_x)) * _q(1, _L(l) - 2)


def _green(j, source):
    # L_J T_n = (n(n+1)-J(J+1)) T_n. Monicity permits triangular inversion.
    out = _R.zero
    while source:
        (n,) = source.LM
        assert n >= 2 and n != j, (j, source)
        tide = _tide(n)
        out += tide * (source.LC / (_L(n) - _L(j)))
        source = source - tide * source.LC
    return out


@cache
def _wronskian(a, b):
    t, u = _tide(a), _tide(b)
    return t * u.diff(_x) - t.diff(_x) * u


@cache
def _mixed_source(a, b):
    """Ordered E_a B_b projection of minus the densitized twist equation."""
    t, u, k = _tide(a), _tide(b), _linear_k(a)
    return -(_D * k * u.diff(_x)).diff(_x) + 4 * k * u.exquo(_D) + 8 * t.diff(_x) * u


@cache
def _polar_pair(kinds, a, b, j):
    la, lb, lj = _L(a), _L(b), _L(j)
    t, u = _tide(a), _tide(b)
    tp, up = t.diff(_x), u.diff(_x)
    s_phi_d = 8 * (t * u).diff(_x)
    s_xa = -(la - lb - lj) * tp * u - (lb - la - lj) * t * up
    s_trace = -2 * (la + lb - lj) * t * u
    s_xx = -4 * tp * up
    if kinds == "EE":
        k, q = _linear_k(a), _linear_k(b)
        kp, qp = k.diff(_x), q.diff(_x)
        s_phi_d = _D * (kp * up + qp * tp) - (k * q).diff(_x) + lb * k * u + la * q * t
        s_xa -= _half(lj) * (k * q).diff(_x)
        s_trace -= lj * k * q
    if j < 2:
        h = _primitive(-(_x ** (j + 1)) * s_trace).exquo(_x ** (j + 2))
        dxx = _D * s_xx
        if kinds == "EE":
            dxx += _D * ((k * q).diff(_x).diff(_x) - kp * qp) + 2 * _x * (k * q).diff(
                _x
            )
        else:
            dxx -= 16 * t.exquo(_D) * u
        if j == 0:
            phi = _primitive((_x * h.diff(_x) + dxx) * _q(1, 4))
        else:
            phi = (_x * h - _D * s_xa) * _q(1, 4)
        xx = _x * h.diff(_x) + _half(lj) * h - 4 * phi.diff(_x) + dxx
        laplace = (
            (_D * phi.diff(_x)).diff(_x) - lj * phi - h.diff(_x) * _half(1) + s_phi_d
        )
        assert xx == laplace == 0, (kinds, a, b, j, xx, laplace)
        return phi, h, _R.zero
    h = _q(4 * ((la - lb) ** 2 - lj * (la + lb)), lj * (lj - 2)) * t * u
    source = _half(1) * h.diff(_x) - _x * h.exquo(_D) + _q(2, lj) * s_xa - s_phi_d
    phi = _green(j, source)
    kp = (_x * h - 4 * phi - _q(2, lj) * _D * s_xa).exquo(_D)
    k = (
        4 * _x * kp + _D * kp.diff(_x) - _x * h.diff(_x) - (_half(lj) + 2) * h - s_trace
    ) * _q(1, lj - 2)
    assert k.diff(_x) == kp, (kinds, a, b, j)
    return phi, h, k


def _electric_exchange(phi, h, k, c, d, j):
    """Cubic electric source linear in the polar quadratic field."""
    lj, lc, ld = _L(j), _L(c), _L(d)
    t, u, q = _tide(c), _tide(d), _linear_k(c)
    tp, qp, pp = t.diff(_x), q.diff(_x), phi.diff(_x)
    # Integral of D_<A D_B>Y_d D^A Y_J D^B Y_c divided by the Gaunt factor.
    tf = _q(ld * (lj + lc) - (lj - lc) ** 2, 4)
    h_out = _q(4, ld * (ld - 2)) * tf * (h * q * _half(1) - 4 * phi * t)
    f_jc, f_cj = _half(lj - lc - ld), _half(lc - lj - ld)
    # The derivative (k q)' cancels between 2Σ_xA/L_d and D Σ_φ.
    div = qp * h * f_cj * _q(1, 4) - 2 * (pp * t * f_jc + tp * phi * f_cj)
    lap_d = (
        _D * ((k.diff(_x) - h.diff(_x) * _half(1)) * tp + qp * pp)
        - h * lc * t
        + k * lc * t
        + q * lj * phi
        + h * t * _q(lj + lc - ld, 4)
    )
    return _integral(
        u * (h_out.diff(_x) * _half(1) + _q(2, ld) * div - lap_d)
        - _x * u.exquo(_D) * h_out
    )


def _electric_axial(ranks, j):
    a, b = ranks[:2]
    la, lb, lc, ld, lj = *map(_L, ranks), _L(j)
    t, u, v, w = map(_tide, ranks)
    return _integral(
        _q(4, lj * (lj - 2))
        * w
        * (
            (lb - la) * t * u * v
            + 2
            * _wronskian(a, b)
            * (
                _D * v.diff(_x)
                + _q(2 * (lj - 2), (lc - 2) * ld) * (_D * v).diff(_x).exquo(_D)
            )
        )
    )
