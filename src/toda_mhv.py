"""Balanced Schwarzschild response from the transverse Hessian of the Toda family.

The radial polynomials and the angular crossing convention are shared with the
real-field calculation; none of its contact, exchange or response kernels enter.
"""

from fractions import Fraction
from functools import cache
from typing import NamedTuple

from sympy.polys.rings import PolyElement

from general_multipole import (
    _D,
    _L,
    _R,
    PAIRINGS,
    _integral,
    _linear_k,
    _multiplicities,
    _q,
    _tide,
    _x,
    crossing,
    spins,
)


class _Leg(NamedTuple):
    lapse: PolyElement
    shift: PolyElement
    trace: PolyElement


class _Source(NamedTuple):
    area: PolyElement
    leg: _Leg
    grad: int
    lapse: PolyElement
    shift: PolyElement


def mhv_channels(ranks):
    """Wilson coefficients of Q_J(W_a W_b | Wbar_c Wbar_d), mass stripped."""
    ranks = tuple(ranks)
    terms = radial_channels(ranks)
    if sum(ranks) % 2:
        return {}
    norm = -8 * _multiplicities("WWww", ranks)
    return {
        j: sum(
            crossing(ranks, k, j, p) * value
            for p, radial in enumerate(terms)
            for k, value in radial.items()
        )
        / norm
        for j in spins(ranks)
    }


def radial_channels(ranks):
    """Polarized bulk Hessian: direct Toda area, followed by two mixed exchanges."""
    if len(ranks) != 4 or any(not isinstance(ell, int) or ell < 2 for ell in ranks):
        raise ValueError("four integer multipole ranks >= 2 are required")
    if sum(ranks) % 2:
        return ({}, {}, {})
    a, b, c, d = ranks
    direct = {j: _direct(a, b, c, d, j) for j in spins(ranks)}
    exchanges = []
    for p in PAIRINGS[1:]:
        i, k, h, m = (ranks[n] for n in p)
        exchanges.append({j: _exchange(i, k, h, m, j) for j in spins((i, k, h, m))})
    return direct, *exchanges


@cache
def _direct(a, b, c, d, j):
    if (a + b + j) % 2 or not j:
        return Fraction(0)
    area = _inverse(j, -_L(j) * _D * _linear_k(a) * _linear_k(b) * _q(1, 4))
    u, v = _leg(c), _leg(d)
    g, h = _hess(c, d, j)
    value = (
        2 * _dd(area) * u.lapse * v.lapse
        - area * _dx(u.lapse) * _dx(v.lapse)
        - 2 * h * area * u.shift * v.shift
        + g * (u.shift * _current(area, v.lapse) + v.shift * _current(area, u.lapse))
        - area * (u.trace * _dd(v.lapse) + v.trace * _dd(u.lapse))
    )
    return _integral(value)


@cache
def _exchange(a, c, b, d, j):
    left, right = _source(a, c, j), _source(b, d, j)
    lj = _L(j)
    value = _D * lj * (lj - 2) * left.shift * right.shift
    if (a + c + j) % 2 == 0:
        u, v = left.lapse, right.lapse
        value += (
            _linear_lapse(left, v)
            + _linear_lapse(right, u)
            + 2 * _dd(_D) * u * v
            - _D * _dx(u) * _dx(v)
        )
    return _integral(value)


def _linear_lapse(source, test):
    area, (u, b, t), g = source.area, source.leg, source.grad
    return (
        2 * _dd(area) * u * test
        - area * _dx(u) * _dx(test)
        + g * b * _current(area, test)
        - t * area * _dd(test)
    )


@cache
def _source(a, c, j):
    """First variation of the lapse and vector constraint, per angular overlap."""
    area, leg = _D * _linear_k(a) * _q(1, 2), _leg(c)
    lj = _L(j)
    g, h = _hess(c, j, a)
    if (a + c + j) % 2:
        g, h, lapse = 1, g - 1, _R.zero
    else:
        lapse = _inverse(j, -area * _dd(leg.lapse))
    vector = g * _current(area, leg.lapse) - 2 * area * leg.shift * h
    current = vector + lj * _current(_D, lapse)
    if j >= 2:
        shift = current.exquo(_D) * _q(1, lj * (lj - 2))
    else:
        assert not current, (a, c, j, current)
        shift = _R.zero
    return _Source(area, leg, g, lapse, shift)


@cache
def _leg(ell):
    tide = _tide(ell)
    return _Leg(-_dx(_D * tide), -tide, _linear_k(ell) * _q(1, 2) - 2 * _x * tide)


def _hess(a, b, j):
    g = (_L(a) + _L(b) - _L(j)) // 2
    return g, g * (g - 1) - _L(a) * _L(b) // 2


def _inverse(j, source):
    """Solve (D d_x²−L_j)u=source with u(±1)=0 and no free tide."""
    out = _R.zero
    while source:
        (degree,) = source.LM
        n = degree - 1
        assert n >= 1 and n != j, (j, source)
        mode = _D if n == 1 else _D * _linear_k(n)
        term = mode * (source.LC / mode.LC)
        out += term * _q(1, _L(n) - _L(j))
        source -= term
    return out


def _current(area, lapse):
    return area * _dx(lapse) - _dx(area) * lapse


def _dx(poly):
    return poly.diff(_x)


def _dd(poly):
    return poly.diff(_x).diff(_x)
