"""Certify fixed-rank quadrupole spectra and selection rules of the balanced quartic."""

import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from typing import NamedTuple

import sympy as sp
import symrs as sr
from sympy.polys.rings import ring

from sec4_toda_mhv_hessian import lead_scale
from sec5_infinite_families import (
    ELL,
    factorial_ratio,
    positive_root,
    racah_3j,
    racah_6j,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cartesian_stf import harmonic_decomposition, poly_mul, sphere_integral_over_pi
from general_multipole import _linear_k, crossing, spins, wilson_channels
from multipole_families import _norm
from toda_mhv import _direct, _exchange, mhv_channels

# Fixed ranks <=4 give profile shifts <=3 in each lapse and polynomial
# degree <=8 before the common D-weighted moment (<=10 x-steps).
LIMIT = 16
FIELD = sp.QQ.frac_field(ELL)
(N,) = FIELD.gens
SLOTS = tuple(product((False, True), range(-3, 8)))
RING, X, *BASIS = ring(["x", *(f"p{i}" for i in range(len(SLOTS)))], FIELD)
PROFILES = dict(zip(SLOTS, BASIS, strict=True))
D = X**2 - 1


def main():
    verify_spectral_identities()
    verify_two_square_and_axial_symrs()
    verify_cartesian_spectra()
    verify_scan()
    verify_stretched_symbols()
    symbolic_family_checks()
    print("PASS all channel-selection and spectrum checks")


def spectral_polynomials(lam, mixed):
    """P and R in the diagonal action coefficient, not twice it (the Hessian)."""
    c, d, e, f, g = (
        (-2356, 13632, 12312, -5664, 19224) if mixed else (5204, -4008, 17352, 6936, -5976)
    )
    p = ((((75 * lam - 499) * lam + c) * lam + d) * lam + e) * lam - 4320
    r = (((5 * lam - 4) * lam + f) * lam + g) * lam + 34560
    return p, r


def mode_weight(ell, m, mixed):
    # Per q² M^(2ell+5), for angular-average orthonormal coefficients of T_L n^L/ell!.
    z = m*m
    if ell == 2:
        return Fraction(64 * z * (4*z - 1), 945) if mixed else Fraction(0)
    lam = ell*(ell+1)
    p, r = spectral_polynomials(lam, mixed)
    den = 2*lam*(lam-2)*(4*lam-15)*(4*lam-3)**2
    return _norm(ell) * Fraction(z*(p-z*r), den)


def verify_spectral_identities():
    lam, z, u = sp.symbols('L z u')
    d = (4*lam-15)*(4*lam-3)
    pj2 = (lam-3*z)/(4*lam-3)
    pj4 = 3*(35*z**2 - 5*(6*lam-5)*z + 3*lam*(lam-2))/(4*d)
    ell = sp.Symbol('n', integer=True)
    def alpha(i):
        return ((ell+i)**2-z)/((2*(ell+i)-1)*(2*(ell+i)+1))
    mu2 = alpha(0)+alpha(1)
    mu4 = mu2**2 + alpha(1)*alpha(2) + alpha(0)*alpha(-1)
    assert sp.cancel((3*mu2-1)/2 - pj2.subs(lam, ell*(ell+1))) == 0
    assert sp.cancel((35*mu4-30*mu2+3)/8 - pj4.subs(lam, ell*(ell+1))) == 0
    for mixed in (False, True):
        p, r = spectral_polynomials(lam, mixed)
        a0 = 8*(15*lam**3-62*lam**2+24*lam+360)/d
        ca, cb = (4188, -7704) if mixed else (-3372, 7416)
        a2 = -2*((((165*lam-818)*lam+ca)*lam+cb)*lam-23760)/(lam*d)
        a4 = -8*r/(27*lam*(lam-2)*(4*lam-3))
        action = (a0/5 + sp.Rational(2,7)*a2*pj2 + sp.Rational(18,35)*a4*pj4)/8
        exact = z*(p-z*r)/(2*lam*(lam-2)*(4*lam-15)*(4*lam-3)**2)
        assert sp.cancel(action-exact) == 0
        for endpoint in (p, p-lam*r):
            assert all(c > 0 for c in sp.Poly(endpoint.subs(lam, 12+u), u).all_coeffs())
    print('PASS spectral polynomial identities, endpoint certificates and normalization')

def verify_two_square_and_axial_symrs():
    """Certify compact two-square weights (p_L, g_ell), chiral dominance, and bare magnetic axial exchange in SymRS."""
    ell, z, u = sr.symbols("ell z u")
    L = ell * (ell + 1)
    t = ell + 1
    dL = (4 * L - 15) * (4 * L - 3)
    H = 2 * L * (L - 2) * dL * (4 * L - 3)
    C = (ell + 2) * (2 * ell + 3)
    pL = L**3 * ((L - 12) * (75 * L + 401) + 2456) + 24 * (L * (568 * L + 513) - 180)
    g_ell = L**2 * (5 * ell * (7 * ell - 4) + 130) + 2 * L * (31 * ell - 86) + 180 * (ell + 4)

    def sr_rat_zero(expr, label):
        assert sr.cancel(expr, conditions=False).is_zero(), (label, expr)

    # Check positivity of p_L and g_ell for all ell >= 3 via u = ell - 3 >= 0.
    for name, expr in (("p_L", pL), ("g_ell", g_ell)):
        shifted = expr.subs({ell: u + 3}).to_polynomial()
        coeffs = [sr.diff(shifted.to_expr(), u, n).subs({u: 0}) for n in range(12)]
        rats = [Fraction(*c.as_rational()) for c in coeffs]
        assert all(c >= 0 for c in rats) and rats[0] > 0, (name, rats)

    # Verify two-square norm reproduces exact modal eigenvalues for EE and EB.
    sq_plus = 9 * z * (t * t - z) / (4 * t * t - 1)
    sq_rot = z * z
    w_modes = {}
    for is_ee in (1, 0):
        c_plus = (4 * t * t - 1) * (pL + is_ee * 2520 * L * (L - 2) * (3 * L - 1)) / (9 * t * t * H)
        c_rot = C * ((ell * ell - 9) * g_ell + (1 - is_ee) * 2520 * L * (L - 2)) / (t * t * H)
        w_two_sq = c_plus * sq_plus + c_rot * sq_rot
        c, d, e, f, g = (-2356, 13632, 12312, -5664, 19224) if not is_ee else (5204, -4008, 17352, 6936, -5976)
        P_S = ((((75 * L - 499) * L + c) * L + d) * L + e) * L - 4320
        R_S = (((5 * L - 4) * L + f) * L + g) * L + 34560
        w_exact = z * (P_S - z * R_S) / H
        sr_rat_zero(w_two_sq - w_exact, f"two-square spectral identity is_ee={is_ee}")
        w_modes[is_ee] = w_two_sq

    # Verify exact chiral-block bridge w_EE - w_EB = 4 w_(22|ll).
    w_chiral = 315 * z * (3 * L - 1 - 5 * z) / (dL * (4 * L - 3))
    sr_rat_zero((w_modes[1] - w_modes[0]) - 4 * w_chiral, "w_EE - w_EB = 4 w_(22|ll)")

    # Verify bare magnetic axial exchange Gram matrix & closed formulas a_{ell-1}, a_{ell+1}.
    def vn(n):
        return (n * n - 4) / (4 * n * n - 1)

    v, w = vn(ell), vn(ell + 1)
    G00 = w * (vn(ell + 2) + w - 1)
    G01 = w
    G11 = (v + vn(ell - 1) - 1) / v
    E_den = (2 * ell - 3) * (2 * ell - 1) * (2 * ell + 3) * (2 * ell + 5)
    expected_a = {
        ell - 1: -(ell - 2) * (ell**5 + 3 * ell**4 + 8 * ell**3 + 12 * ell**2 - 69 * ell - 135) / (ell * (ell - 1) * E_den),
        ell + 1: -(ell + 3) * (ell**5 + 2 * ell**4 + 6 * ell**3 + 4 * ell**2 - 76 * ell + 60) / ((ell + 1) * (ell + 2) * E_den),
    }
    for j, exp_val in expected_a.items():
        J = j * (j + 1)
        a0, a1 = -2 * (J + ell - 4), -2 * v * (J - ell - 5)
        b0 = 2 * ((L - J) * (ell + 2) / (L - 2) - 4)
        b1 = 2 * (-(L - J) * (ell - 1) * v / (L - 2) - 4 * v)
        s0, s1 = a0 + b0, a1 + b1
        quad = s0 * (G00 * a0 + G01 * a1) + s1 * (G01 * a0 + G11 * a1)
        a_j = quad / (8 * J * (J - 2))
        sr_rat_zero(a_j - exp_val, f"bare magnetic axial exchange a_{j}")
    for name, num in (
        ("a_{ell-1} num", ell**5 + 3 * ell**4 + 8 * ell**3 + 12 * ell**2 - 69 * ell - 135),
        ("a_{ell+1} num", ell**5 + 2 * ell**4 + 6 * ell**3 + 4 * ell**2 - 76 * ell + 60),
    ):
        shifted = num.subs({ell: u + 3}).to_polynomial().to_expr()
        coeffs = [sr.diff(shifted, u, n).subs({u: 0}) for n in range(6)]
        rats = [Fraction(*c.as_rational()) for c in coeffs]
        assert all(c > 0 for c in rats), (name, rats)
    print("PASS SymRS compact two-square weights, chiral bridge, and negative bare magnetic axial exchange", flush=True)


def verify_cartesian_spectra():
    # Rotate the distinguished axis to z. q=1 gives -P_2, whose square is P_2².
    p2 = {(0,0,2): Fraction(1), (2,0,0): Fraction(-1,2), (0,2,0): Fraction(-1,2)}
    components = harmonic_decomposition(poly_mul(p2, p2))
    modes = 0
    for ell in range(2, 9):
        ranks = (2, 2, ell, ell)
        coeffs = {s: wilson_channels(s, ranks) for s in ('EEEE', 'EEBB', 'BBEE')}
        for m in range(ell+1):
            seed = {(m-k, k, ell-m): Fraction((-1)**(k//2)*comb(m,k)) for k in range(0,m+1,2)}
            probe = harmonic_decomposition(seed)[ell]
            square = poly_mul(probe, probe)
            norm = sphere_integral_over_pi(square)/4
            assert norm > 0
            overlaps = {j: sphere_integral_over_pi(poly_mul(h, square))/4 for j,h in components.items()}
            for s, w in coeffs.items():
                actual = sum(w[j]*overlap for j, overlap in overlaps.items())
                assert actual == norm*mode_weight(ell, m, s != 'EEEE'), (ell, m, s, actual)
            modes += 1
    print(f'PASS {modes} independent Cartesian modes × 3 real Wilson sectors, ell=2..8')


def verify_scan():
    sectors = channels = zeros = 0
    for a,b in ((2,2),(2,3),(2,4),(3,3),(3,4),(4,4)):
        for delta in range(5):
            for ell in range(2,9):
                ranks = a,b,ell,ell+delta
                k = mhv_channels(ranks)
                sectors += 1
                channels += len(k)
                zeros += sum(v == 0 for v in k.values())
                if sum(ranks) % 2:
                    assert not k, ranks
                    continue
                assert set(k) == set(spins(ranks)), ranks
                for j, value in k.items():
                    bose = j%2 and (a == b or not delta)
                    singlet = j == 0 and a == b and not delta and ell != a
                    dipole = j == 1 and b == a+1 and delta == 1 and ell != a
                    assert (value == 0) == bool(bose or singlet or dipole or delta == a+b), (ranks,j,value)
    # Keep the extra ell=9 requested for the unequal low pair and exercise larger saturations.
    assert mhv_channels((2,3,9,10))[1] == 0
    for a,ell in ((5,2),(5,3),(5,4),(5,6),(5,7),(6,2),(6,5),(7,8)):
        assert mhv_channels((a,a,ell,ell))[0] == 0
        assert mhv_channels((a,a+1,ell,ell+1))[1] == 0
    for a in range(2, 9):
        singlet = -_norm(a)**2 * Fraction(a*(a+1)*(2*a+1), 16)
        dipole = -_norm(a)*_norm(a+1) * Fraction(a*(a+2)*(2*a+1)*(2*a+3), 8*(a+1))
        assert mhv_channels((a,a,a,a))[0] == singlet
        assert mhv_channels((a,a+1,a,a+1))[1] == dipole
    for a,b,c in ((2,2,2),(2,2,3),(2,3,2),(2,3,3),(2,4,5),(3,4,8),(5,6,9)):
        assert mhv_channels((a,b,c,a+b+c)) == {a+b: 0}
        assert not mhv_channels((a,b,c,a+b+c+2))
    assert (sectors, channels, zeros) == (210, 532, 171)
    print(f'PASS exhaustive zero masks in {sectors} ordered sectors, {channels} allowed channels; saturation controls')


def verify_stretched_symbols():
    a,b,c = sp.symbols('a b c', positive=True)
    j, d = a+b, a+b+c
    eig = lambda n: n*(n+1)
    lj, la, lb, lc, ld = map(eig,(j,a,b,c,d))
    h = -8*a*b/(j*(j-1))
    v = 4*a*b*(j+1)
    q = h - 2*v/lj
    k = ((j+3)*q-(j+lj/2+2)*h-4*a*b)/(lj-2)
    leading = (4*((la-lb)**2-lj*(la+lb))/(lj*(lj-2))-h,
               -(la-lb-lj)*a - (lb-la-lj)*b - v, q-j*h, k-h,
               j*c*(k-h/2)+(k-h)*lc+(lj+lc-ld)*h/4,
               -c*(d+1)*(k-h/2)+(lc+ld-lj)*h/4, a*b+(la+lb-lj)/2)
    assert all(sp.cancel(x) == 0 for x in leading)
    print('PASS stretched top-coefficient identities in Q(a,b,c)')


def symbolic_family_checks():
    """Prove the stable low-spin identities and check every finite anchor."""
    singlets = ((2, -Fraction(32, 15)), (3, -Fraction(64, 525)), (4, -Fraction(1024, 108045)))
    for a, exception in singlets:
        for vertex in _projection(a, a, 0, 0):
            _assert_identity((vertex,), (a, a, 0, 0))
        _check_anchors(a, a, 0, 0, {a: exception})
    dipoles = ((2, 2, -Fraction(256, 135)), (3, 3, -Fraction(32, 245)))
    for a, ell0, exception in dipoles:
        pieces = _projection(a, a + 1, 1, 1)
        expected = _dipole_certificate(a)
        for actual, want in zip(pieces, expected, strict=True):
            _assert_identity((actual, -want), (a, a + 1, 1, 1))
        _assert_identity(pieces, (a, a + 1, 1, 1))
        _check_anchors(a, a + 1, 1, 1, {ell0: exception})
    norm = 2 * _eigen(N + 1) * (_eigen(N + 1) - 2) / (2 * N + 3)
    scale_ratio = (2 * N + 1) / (N - 1)
    for j, want in _quadrupole_octupole_formulas().items():
        actual = -sum(_projection(2, 3, 1, j)) * scale_ratio / (8 * norm)
        _assert_identity((actual, -want), (2, 3, 1, j))
        _check_normalized_anchors(j, want)
    assert mhv_channels((2, 3, 2, 3)) == {
        1: -Fraction(256, 135),
        2: Fraction(8, 165),
        3: Fraction(2408, 495),
        4: Fraction(2936, 111375),
        5: -Fraction(416, 1125),
    }
    print("PASS symbolic Toda low-spin cancellations and complete 23|ell,ell+1 formulas")


def _projection(a, b, delta, j):
    direct = _symbolic_direct(a, b, delta, j)
    scale = lead_scale(LIMIT) * lead_scale(LIMIT + delta)
    ranks = (a, b, LIMIT, LIMIT + delta)
    assert _at(direct, LIMIT) * scale == _direct(*ranks, j), (ranks, j)
    pieces = [direct]
    for pairing, left, right in ((1, a, b), (2, b, a)):
        total = FIELD.zero
        lo, hi = max(-left, delta - right), min(left, delta + right)
        for k in range(lo, hi + 1):
            radial = _symbolic_exchange(left, right, delta, k)
            w = _crossed_weight(a, b, delta, j, k, pairing)
            jp = LIMIT + k
            assert _at(w, LIMIT) == crossing(ranks, jp, j, pairing), (ranks, j, jp)
            assert _at(radial, LIMIT) * scale == _exchange(
                left, LIMIT, right, LIMIT + delta, jp
            ), (ranks, j, jp)
            total += w * radial
        pieces.append(total)
    return tuple(pieces)


def _dipole_certificate(a):
    m = N + 1
    z = m**2
    if a == 2:
        base = 8 * z * (z - 1)**2 / (5 * (4*z - 25) * (4*z - 9) * (4*z - 1))
        even = 11*z**3 - 126*z**2 - 543*z + 3700
        odd = m * (3*z**2 + 19*z - 160)
    else:
        base = 4*z*(z - 1)**2 / (105 * (4*z - 49)*(4*z - 25)*(4*z - 9)*(4*z - 1))
        even = 201*z**4 - 4900*z**3 - 22951*z**2 + 727130*z - 2310840
        odd = m * (47*z**3 + 272*z**2 - 12547*z + 46788)
    return -2*base*odd, base*(even + odd), base*(-even + odd)


def _quadrupole_octupole_formulas():
    m = N + 1
    z = m**2
    q = (4*z - 25) * (4*z - 9)
    return {
        2: 70*m / q,
        3: 3150*(z - 5) / q,
        4: -14*m*(37*z - 400) / (15*(z - 4)*q),
        5: -3528*(z - 5) / (5*(z - 4)*(4*z - 9)),
    }


def _check_anchors(a, b, delta, j, exceptions):
    for ell in range(2, LIMIT):
        ranks = (a, b, ell, ell + delta)
        actual = mhv_channels(ranks)[j]
        assert actual == exceptions.get(ell, 0), (ranks, j, actual)


def _check_normalized_anchors(j, want):
    for ell in range(3, LIMIT):
        n = ell + 1
        lam = _eigen(n)
        norm = lead_scale(n)**2 * Fraction(2*lam*(lam - 2), 2*n + 1)
        ranks = (2, 3, ell, n)
        actual = mhv_channels(ranks)[j] / norm
        assert actual == _at(want, ell), (ranks, j, actual)


def _at(value, ell):
    return FIELD.to_sympy(value).subs(ELL, ell)


def _assert_identity(values, label):
    rational = tuple(FIELD.to_sympy(value) for value in values)
    denominators = tuple(sp.denom(value) for value in rational)
    assert all(not sp.Poly(d, ELL).count_roots(LIMIT, sp.oo) for d in denominators), label
    common = sp.lcm_list(denominators)
    ell = sr.Symbol("ell")
    exact = sr.integer(0)
    for value in rational:
        cleared = sp.Poly(sp.cancel(common*value), ELL)
        for (power,), c in cleared.terms():
            coef = sr.rational(int(c.p), int(c.q))
            exact += coef * ell**power if power else coef
    assert sr.expand(exact) == sr.integer(0), (label, exact)


def _symbolic_direct(a, b, delta, j):
    if j == 0 or (a + b + j) % 2:
        return FIELD.zero
    source = -_eigen(j) * _area_over_d(a) * _area_over_d(b)
    s = RING.zero
    while source:
        n = source.LM[0] + 1
        assert (n - j) % 2
        mode = _area_over_d(n) if n >= 2 else RING.one
        term = mode * (source.LC / mode.LC)
        s += term / (_eigen(n) - _eigen(j))
        source -= term
    u, v = _tide_profile(0), _tide_profile(delta)
    g, h = _hess(N, N + delta, j)
    return _integrate_weighted(
        2*(D*s).diff(X).diff(X)*D*u.lapse_over_d*v.lapse_over_d
        - s*u.lapse_derivative*v.lapse_derivative
        - 2*h*s*u.shift*v.shift
        + g*(u.shift*_current_over_d(s, v) + v.shift*_current_over_d(s, u))
        - s*(u.trace*v.lapse_second + v.trace*u.lapse_second)
    )


@cache
def _symbolic_exchange(a, b, delta, k):
    j = N + k
    lj = _eigen(j)
    left = _mixed_profile(a, 0, k)
    right = _mixed_profile(b, delta, k)
    result = lj*(lj - 2)*left.shift*right.shift
    if (a + k) % 2 == 0:
        assert (b + delta + k) % 2 == 0
        g_left, _ = _hess(N, j, a)
        g_right, _ = _hess(N + delta, j, b)
        result += (
            _lapse_vertex(_area_over_d(a), _tide_profile(0), right, g_left)
            + _lapse_vertex(_area_over_d(b), _tide_profile(delta), left, g_right)
            + 4*D*left.lapse_over_d*right.lapse_over_d
            - left.lapse_derivative*right.lapse_derivative
        )
    return _integrate_weighted(result)


def _lapse_vertex(s, tide, test, g):
    return (
        2*(D*s).diff(X).diff(X)*D*tide.lapse_over_d*test.lapse_over_d
        - s*tide.lapse_derivative*test.lapse_derivative
        + g*tide.shift*_current_over_d(s, test)
        - s*tide.trace*test.lapse_second
    )


def _current_over_d(s, lapse):
    return (
        s*(lapse.lapse_derivative - 2*X*lapse.lapse_over_d)
        - D*s.diff(X)*lapse.lapse_over_d
    )


class _Profile(NamedTuple):
    lapse_over_d: object
    lapse_derivative: object
    lapse_second: object
    shift: object


class _Tide(NamedTuple):
    lapse_over_d: object
    lapse_derivative: object
    lapse_second: object
    shift: object
    trace: object


@cache
def _tide_profile(offset):
    lam = _eigen(N + offset)
    p, dp = PROFILES[False, offset], PROFILES[True, offset]
    tide = lam*p - 2*X*dp
    strength = -(lam - 2)
    return _Tide(strength*dp, strength*lam*p, strength*lam*dp, -tide, -2*dp - 2*X*tide)


@cache
def _mixed_profile(a, offset, k):
    n, j = N + offset, N + k
    lj = _eigen(j)
    s, tide = _area_over_d(a), _tide_profile(offset)
    g, h = _hess(n, j, a)
    u = du = ddu = RING.zero
    if (a + offset + k) % 2:
        g, h = 1, g - 1
    else:
        coefs = _multiply_differentiated_mode(s, offset)
        for mode, coefficient in coefs.items():
            assert (mode - k) % 2
            mode_lam = _eigen(N + mode)
            inv = _eigen(n)*(_eigen(n) - 2)*coefficient / (mode_lam - lj)
            p, dp = PROFILES[False, mode], PROFILES[True, mode]
            u += inv*dp
            du += inv*mode_lam*p
            ddu += inv*mode_lam*dp
    shift = (
        g*_current_over_d(s, tide) - 2*h*s*tide.shift + lj*(du - 2*X*u)
    ) / (lj*(lj - 2))
    return _Profile(u, du, ddu, shift)


def _multiply_differentiated_mode(s, offset):
    coefs = {}
    for (power, *_), wt in s.items():
        for mode, q in _x_steps(offset, power, True).items():
            coefs[mode] = coefs.get(mode, FIELD.zero) + wt*q
    return coefs


@cache
def _area_over_d(a):
    return sum((FIELD(q)*X**i for (i,), q in _linear_k(a).items()), RING.zero) / 2


def _integrate_weighted(poly):
    """Contract the two stripped high profiles using the D-weighted Gram forms."""
    total = FIELD.zero
    for (power, *exponents), coef in poly.items():
        a, b = (slot for slot, times in zip(SLOTS, exponents, strict=True)
                for _ in range(times))
        total += coef * _weighted_moment(power, *sorted((a, b)))
    return total


@cache
def _weighted_moment(power, a, b):
    da, i = a
    db, j = b
    norm = 2 / (2*(N + i) + 1)
    if da and db:
        return -_eigen(N + i) * norm * _x_steps(j, power, True).get(i, FIELD.zero)
    if db:
        # D P′_n = n(x P_n - P_(n-1)).
        return (N + j)*norm*(
            _x_steps(j, power + 1, False).get(i, FIELD.zero)
            - _x_steps(j - 1, power, False).get(i, FIELD.zero)
        )
    return norm*(
        _x_steps(j, power + 2, False).get(i, FIELD.zero)
        - _x_steps(j, power, False).get(i, FIELD.zero)
    )


@cache
def _x_steps(offset, power, derivative):
    assert LIMIT + offset - power >= int(derivative), (offset, power, derivative)
    if not power:
        return {offset: FIELD.one}
    result = {}
    for k, coef in _x_steps(offset, power - 1, derivative).items():
        n = N + k
        up, down = (n, n + 1) if derivative else (n + 1, n)
        result[k + 1] = result.get(k + 1, FIELD.zero) + coef*up/(2*n + 1)
        result[k - 1] = result.get(k - 1, FIELD.zero) + coef*down/(2*n + 1)
    return result


def _crossed_weight(a, b, delta, j, k, pairing):
    left, right = (a, b) if pairing == 1 else (b, a)
    jp, high = ELL + k, ELL + delta
    axial = (left + k) % 2
    direct_axial = (a + b + j) % 2
    m, n = (-1, 1) if axial else (0, 0)
    p, q = (-1, 1) if direct_axial else (0, 0)
    symbols = (
        (racah_6j(left, right, j, high, ELL, jp, LIMIT), 1),
        (racah_3j(left, ELL, jp, m, n, LIMIT), 1),
        (racah_3j(right, high, jp, m, n, LIMIT), 1),
        (racah_3j(a, b, j, p, q, LIMIT), -1),
        (racah_3j(ELL, high, j, p, q, LIMIT), -1),
    )
    factors = Counter()
    scalar = sp.Integer(1)
    phase = ELL + b + (j if pairing == 2 else 0) + axial - direct_axial
    for (radicand, tail, sign), exponent in symbols:
        if not tail and exponent == 1:
            return FIELD.zero
        if exponent == -1:
            assert not sp.Poly(sp.numer(tail), ELL).count_roots(LIMIT, sp.oo), tail
        for key, count in radicand.items():
            factors[key] += count*exponent
        scalar *= tail**exponent
        phase += sign*exponent
    phase = sp.expand(phase)
    assert phase.coeff(ELL) % 2 == 0
    squared = (_eigen(a)*_eigen(b)*_eigen(ELL)*_eigen(high))**(axial - direct_axial)
    root = positive_root(factorial_ratio(factors)*squared, LIMIT)
    return FIELD.from_sympy((2*jp + 1)*(-1)**phase.subs(ELL, 0)*scalar*root)


def _eigen(n):
    return n*(n + 1)


def _hess(a, b, j):
    g = (_eigen(a) + _eigen(b) - _eigen(j)) / 2
    return g, g*(g - 1) - _eigen(a)*_eigen(b) / 2


if __name__ == "__main__":
    main()
