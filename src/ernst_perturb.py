"""Exact perturbative solver for stationary vacuum GR in Fermi-Ernst variables (phi, beta, gamma_ij).

Equations (in units M = 1, coordinates (x, u = cos(theta), varphi)):
  G_phi = Delta_gamma(phi) + 4 * tanh(2*beta) * gamma^{ij} d_i(beta) d_j(phi) = 0
  G_beta = Delta_gamma(beta) - sinh(4*beta) * gamma^{ij} d_i(phi) d_j(phi) = 0
  G_{ij} = R_{ij}[gamma] - 2 * cosh^2(2*beta) * d_i(phi) d_j(phi) - 2 * d_i(beta) d_j(beta) = 0

Gauge on gamma_{ij}:
  gamma_{xx} = 1 + H2
  gamma_{uu} = (x^2 - 1)/(1 - u^2) * (1 + K)
  gamma_{pp} = (x^2 - 1)*(1 - u^2) * (1 + K)
  gamma_{up} = 0
  gamma_{xu} = +(1/(1 - u^2)) * d_p(h1)
  gamma_{xp} = -(1 - u^2) * d_u(h1)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction

import symrs as sr

X, U = sr.symbols('x u')
ZERO = sr.integer(0)
ONE = sr.integer(1)


@dataclass(frozen=True)
class CMode:
    """Complex Fourier mode representing (re(x,u) + i*im(x,u)) * (1-u^2)^(p/2) * exp(i*m*phi).

    Here p = abs(m) % 2 is determined by m.
    """
    m: int
    re: sr.Expr
    im: sr.Expr

    @property
    def p(self) -> int:
        return abs(self.m) & 1

    def is_zero(self) -> bool:
        return self.re == ZERO and self.im == ZERO

    def simplify(self) -> CMode:
        return CMode(self.m, _clean(self.re), _clean(self.im))

    def __neg__(self) -> CMode:
        return CMode(self.m, -self.re, -self.im)

    def scale(self, c: sr.Expr | int | Fraction) -> CMode:
        if isinstance(c, Fraction):
            c = sr.rational(c.numerator, c.denominator)
        return CMode(self.m, _clean(self.re * c), _clean(self.im * c))

    def mul_i(self) -> CMode:
        return CMode(self.m, -self.im, self.re)

    def add(self, other: CMode) -> CMode:
        if other.is_zero():
            return self
        if self.is_zero():
            return other
        assert self.m == other.m, f'Cannot add modes m={self.m} and m={other.m}'
        return CMode(self.m, _clean(self.re + other.re), _clean(self.im + other.im))

    def sub(self, other: CMode) -> CMode:
        return self.add(-other)

    def mul(self, other: CMode) -> CMode:
        if self.is_zero() or other.is_zero():
            return CMode(self.m + other.m, ZERO, ZERO)
        fac = (ONE - U**2) if (self.p == 1 and other.p == 1) else ONE
        re = _clean((self.re * other.re - self.im * other.im) * fac)
        im = _clean((self.re * other.im + self.im * other.re) * fac)
        return CMode(self.m + other.m, re, im)

    def dx(self) -> CMode:
        if self.is_zero():
            return self
        return CMode(self.m, _clean(sr.diff(self.re, X)), _clean(sr.diff(self.im, X)))

    def du(self) -> CMode:
        if self.is_zero():
            return self
        if self.p == 0:
            return CMode(self.m, _clean(sr.diff(self.re, U)), _clean(sr.diff(self.im, U)))
        # d/du [ f * (1-u^2)^(1/2) ] = [ f' - u/(1-u^2) * f ] * (1-u^2)^(1/2)
        re = _clean(sr.diff(self.re, U) - U * self.re / (ONE - U**2))
        im = _clean(sr.diff(self.im, U) - U * self.im / (ONE - U**2))
        return CMode(self.m, re, im)

    def dp(self) -> CMode:
        if self.is_zero() or self.m == 0:
            return CMode(self.m, ZERO, ZERO)
        # d/dphi (re + i im) e^{i m phi} = (-m im + i m re) e^{i m phi}
        return CMode(self.m, _clean(-self.m * self.im), _clean(self.m * self.re))


def _clean(e: sr.Expr) -> sr.Expr:
    if e == ZERO:
        return ZERO
    return sr.cancel(e, conditions=False)


def cm_zero(m: int = 0) -> CMode:
    return CMode(m, ZERO, ZERO)


def cm_real(e: sr.Expr, m: int = 0) -> CMode:
    return CMode(m, _clean(e), ZERO)


def legendre_P(l: int, u: sr.Expr = U) -> sr.Expr:
    p0, p1 = ONE, u
    if l == 0:
        return p0
    if l == 1:
        return p1
    for n in range(2, l + 1):
        p0, p1 = p1, sr.expand(((2 * n - 1) * u * p1 - (n - 1) * p0) * sr.rational(1, n))
    return p1


def assoc_legendre_poly(l: int, m: int, u: sr.Expr = U) -> sr.Expr:
    """Return polynomial Q_{l,m}(u) such that P_l^m(u) = (-1)^m (1-u^2)^(m/2) Q_{l,m}(u) (Condon-Shortley).

    For m >= 0: Q_{l,m}(u) = d^m/du^m P_l(u).
    """
    assert 0 <= m <= l
    return sr.expand(legendre_P(l, u).diff(u, m))


def T_poly(l: int, x: sr.Expr = X) -> sr.Expr:
    """Growing horizon-regular polynomial T_l(x) = x^l + ... solving L_l T_l = 0."""
    assert l >= 2
    # T_l(x) = (2^l (l!)^2 / (l(l-1)(2l)!)) * (x^2 - 1) * d^2/dx^2 P_l(x)
    d2p = sr.expand(sr.diff(legendre_P(l, x), x, 2))
    coeff = Fraction(2**l * math.factorial(l)**2, l * (l - 1) * math.factorial(2 * l))
    return sr.expand(sr.rational(coeff.numerator, coeff.denominator) * (x**2 - ONE) * d2p)


def unnorm_Y(l: int, m: int) -> CMode:
    """Unnormalized spherical harmonic tilde{Y}_{l,m} = (1-u^2)^(|m|/2) d^|m| P_l / du^|m| * exp(i*m*phi).

    Relation to orthonormal Condon-Shortley Y_{l,m}:
      Y_{l,m} = N_{l,m} * tilde{Y}_{l,m}, where for m >= 0:
      N_{l,m} = (-1)^m * sqrt((2l+1)/(4*pi) * (l-m)!/(l+m)!).
      For m < 0: Y_{l,-|m|} = (-1)^|m| Y^*_{l,|m|} => N_{l,-|m|} = +sqrt((2l+1)/(4*pi) * (l-|m|)!/(l+|m|)!).
    """
    am = abs(m)
    assert am <= l
    q = assoc_legendre_poly(l, am, U)
    # Factor out (1-u^2)^(p/2) where p = am % 2, leaving (1-u^2)^((am - p)/2) * q(u)
    p = am & 1
    extra = (ONE - U**2) ** ((am - p) // 2)
    return CMode(m, sr.expand(extra * q), ZERO)


def Y_norm_sq(l: int, m: int) -> Fraction:
    """Return 4*pi * |N_{l,m}|^2 = (2l+1) * (l-|m|)! / (l+|m|)!, so integral |tilde{Y}_{l,m}|^2 dOmega = 4*pi / Y_norm_sq."""
    am = abs(m)
    return Fraction((2 * l + 1) * math.factorial(l - am), math.factorial(l + am))


def Y_sign(l: int, m: int) -> int:
    """Condon-Shortley sign of N_{l,m}: (-1)^m for m >= 0, +1 for m < 0."""
    return (-1)**m if m >= 0 else 1


def project_u(mode: CMode, l: int) -> tuple[sr.Expr, sr.Expr]:
    """Project CMode (at its fixed m) onto tilde{Y}_{l,m}: returns (c_re(x), c_im(x)) such that
    mode = sum_l (c_re + i c_im) tilde{Y}_{l,m}.

    Uses orthogonality: int_{-1}^1 [tilde{Y}_{l,m} * tilde{Y}_{l',m}] du = 2 / Y_norm_sq(l, m) * delta_{l,l'}.
    """
    am = abs(mode.m)
    if l < am or mode.is_zero():
        return (ZERO, ZERO)
    # Multiply mode by tilde{Y}_{l,m}: both have factor (1-u^2)^(p/2), so product has (1-u^2)^p * extra * q(u)
    q = assoc_legendre_poly(l, am, U)
    # CAREFUL! mode.re represents f(x,u) where actual value is f(x,u)*(1-u^2)^(p/2).
    # tilde{Y}_{l,m} = q(u) * (1-u^2)^(am/2).
    # Product = f(x,u) * q(u) * (1-u^2)^((am + p)/2).
    # Since am and p have the same parity, (am + p) is even!
    p = am & 1
    w = sr.expand((ONE - U**2) ** ((am + p) // 2) * q)
    norm_inv = Y_norm_sq(l, mode.m) / 2  # divide by (2 / Y_norm_sq)
    fac = sr.rational(norm_inv.numerator, norm_inv.denominator)
    c_re = _integrate_u_rational(mode.re * w) * fac if mode.re != ZERO else ZERO
    c_im = _integrate_u_rational(mode.im * w) * fac if mode.im != ZERO else ZERO
    return (_clean(c_re), _clean(c_im))


def _integrate_u_rational(expr: sr.Expr) -> sr.Expr:
    """Integrate an expression polynomial in u (with rational functions of x as coefficients) over u in [-1, 1]."""
    e = _clean(expr)
    if e == ZERO:
        return ZERO
    return _clean(sr.integrate(e, (U, -ONE, ONE)).without_conditions())


if __name__ == '__main__':
    # Quick self-test of T_l and unnorm_Y projection
    for l in (2, 3, 4):
        T = T_poly(l)
        L = l * (l + 1)
        ode = _clean(sr.diff((X**2 - ONE) * sr.diff(T, X), X) - (L + 4 / (X**2 - ONE)) * T)
        print(f'T_{l} = {T}, ode_res = {ode}')
    y21 = unnorm_Y(2, 1)
    y31 = unnorm_Y(3, 1)
    prod = y21.mul(y31)
    for l in range(2, 6):
        c = project_u(prod, l)
        print(f'proj(tildeY_21 * tildeY_31, l={l}) = {c}')