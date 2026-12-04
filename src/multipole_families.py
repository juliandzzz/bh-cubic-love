"""Closed Schwarzschild cubic brackets in the ordered (22|ell,ell+delta) basis."""

from fractions import Fraction
from math import factorial
from typing import Literal

Species = Literal["EEEE", "BBBB", "EEBB", "BBEE", "EBEB", "BEEB", "EBBE", "BEBE"]
_ALL_SPECIES = ("EEEE", "BBBB", "EEBB", "BBEE", "EBEB", "BEEB", "EBBE", "BEBE")


def family_braces(species: Species, ell: int, delta: int) -> dict[int, Fraction]:
    """Return the unnormalized obstruction brackets; EE|BB has electric quadrupoles.

    The angular basis is the product of two projections used in Eq. (E2) of
    arXiv:2612.04246. The pure electric and magnetic brackets coincide here.
    These are the braces of the paper’s channel formula before matching.
    """
    if species not in _ALL_SPECIES or ell < 2 or delta not in (0, 1, 2):
        raise ValueError((species, ell, delta))
    if delta == 1:
        return {}
    if species in ("EBEB", "BEEB", "EBBE", "BEBE"):
        values = _alternating(ell, delta)
        if species in ("BEEB", "EBBE"):
            return {j: (-1)**j * v for j, v in values.items()}
        return values
    mixed = species in ("EEBB", "BBEE")
    if delta == 2:
        return _separated(ell, mixed)
    if ell == 2:
        if mixed:
            return {0: Fraction(1024, 15), 1: Fraction(0), 2: Fraction(-3328, 15),
                    3: Fraction(0), 4: Fraction(4096, 135)}
        return dict.fromkeys(range(5), Fraction(0))
    return _diagonal(ell, mixed)


def complex_family_channels(ell: int, delta: int) -> dict[int, Fraction]:
    """Q_J(W_2 W_2 | Wbar_ell Wbar_{ell+delta}) coefficients, W = E + iB."""
    norm = 32 if delta == 0 else 16
    pure = family_braces("EEEE", ell, delta)
    mixed = family_braces("EEBB", ell, delta)
    return {j: (value - mixed[j]) / norm for j, value in pure.items()}


def _diagonal(ell: int, mixed: bool) -> dict[int, Fraction]:
    l = ell * (ell + 1)
    d = (4*l-15)*(4*l-3)
    a2, b2, a4, b4 = (4188, -7704, -5664, 19224) if mixed else (-3372, 7416, 6936, -5976)
    n = _norm(ell)
    return {
        0: n * Fraction(8 * (((15*l-62)*l+24)*l+360), d),
        1: Fraction(0),
        2: n * Fraction(-2 * ((((165*l-818)*l+a2)*l+b2)*l-23760), l*d),
        3: Fraction(0),
        4: n * Fraction(-8 * ((((5*l-4)*l+a4)*l+b4)*l+34560), 27*l*(l-2)*(4*l-3)),
    }


def _separated(ell: int, mixed: bool) -> dict[int, Fraction]:
    y = ell*(ell+3)
    if mixed:
        coeff = Fraction(4*(5*y*y+14*y+368), 3*(ell+1)*(ell+2))
    else:
        coeff = Fraction(4*(ell-2)*(ell+5)*(5*y*y+64*y+168), 3*ell*(ell+1)*(ell+2)*(ell+3))
    j4 = _norm(ell+2) * coeff
    return {2: -Fraction(3*y, (2*ell-1)*(2*ell+7)) * j4, 3: Fraction(0), 4: j4}


def _alternating(ell: int, delta: int) -> dict[int, Fraction]:
    if delta == 2:
        y = ell*(ell+3)
        n = _norm(ell+2)
        return {
            2: n * Fraction(1680, 4*y-7),
            3: n * Fraction(-4*((2*y+7)*y*y-4*y-140), y*(y+2)*(4*y-7)),
            4: n * Fraction(-560, y),
        }
    if ell == 2:
        return {0: Fraction(-512, 15), 1: Fraction(-128, 27), 2: Fraction(1664, 15),
                3: Fraction(128, 27), 4: Fraction(-2048, 135)}
    l = ell*(ell+1)
    d = (4*l-15)*(4*l-3)
    n = _norm(ell)
    return {
        0: Fraction(0),
        1: n * Fraction(-40*(l-6)*((3*l+7)*l+30), 3*l*d),
        2: n * Fraction(7560*(l-2), d),
        3: n * Fraction(20*((((13*l-44)*l+24)*l-216)*l+2160), 9*l*(l-2)*d),
        4: n * Fraction(-5600, 3*(4*l-3)),
    }


def _norm(ell: int) -> Fraction:
    return Fraction(2**(2*ell+1)*factorial(ell)**2*factorial(ell-2)*factorial(ell+2),
                    (2*ell+1)*factorial(2*ell)**2)
