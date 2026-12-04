"""Exact fourth-order stationary tidal radial computation."""

from __future__ import annotations

import argparse
import sys
from contextlib import contextmanager
from dataclasses import dataclass
from itertools import count
from math import comb, factorial
from pathlib import Path
from unittest.mock import patch

import symrs as sr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ernst_perturb import (
    ONE,
    ZERO,
    CMode,
    T_poly,
    X,
    _clean,
    cm_zero,
    project_u,
    unnorm_Y,
)
from solver import (
    PSeries,
    compute_field_equations,
    linear_K_from_T,
    solve_order_n_key,
    subkeys_of,
)

Z = sr.Symbol("Z")  # log(x+1) on the exterior, x > 1
_P = X**2 - ONE
_T = X + ONE
_H = X - ONE
RADIAL_LOG2 = sr.Symbol("radialLog2")  # The constant log(2), not a jet.
_PRIMITIVES: dict[sr.Expr, sr.Expr] = {}
_PRIMITIVE_IDS = count()


@dataclass(frozen=True)
class RadialSolution:
    """An exact radial expression; `elementary` means no quadrature was needed."""

    expr: sr.Expr
    elementary: bool


def radial_diff(expr: sr.Expr) -> sr.Expr:
    """Differentiate on Z=log(x+1) and on the registered quadrature trajectory."""
    result = sr.diff(expr, X) + sr.diff(expr, Z) / _T
    for symbol in expr.free_symbols():
        if symbol in _PRIMITIVES:
            result += sr.diff(expr, symbol) * _PRIMITIVES[symbol]
    return _clean(result)


def apply_L(l: int, expr: sr.Expr) -> sr.Expr:
    """The radial operator in solver.py, on the full differential algebra."""
    return _clean(radial_diff(_P * radial_diff(expr)) - (l * (l + 1) + 4 / _P) * expr)


def radial_primitive(source: sr.Expr) -> sr.Expr:
    """An exact primitive with no log-free x**0 term when Z is held formal;
    otherwise the horizon-normalized definite integral, if convergent.
    """
    source = _clean(source)
    coefficients = _laurent_coefficients(source)
    if coefficients is None:
        poles = _horizon_laurent(source, -1)
        if any(c != ZERO for c in poles.values()):
            raise ValueError(f"Horizon primitive does not converge: {poles}")
        result = _register_primitive(source)
    else:
        terms = {k + 1: _solve_z_linear(k + 1, c) for k, c in coefficients.items()}
        constant = sum((c.subs({Z: ZERO}) for k, c in terms.items() if k >= 0), ZERO)
        result = _clean(sum((_T**k * c for k, c in terms.items()), ZERO) - constant)
    assert radial_diff(result) == source
    return result


def solve_L_horizon_regular(l: int, source: sr.Expr) -> RadialSolution:
    """Invert L_l analytically at x=1 on the horizon-adjacent exterior.

    An elementary solution in Q[x+1, 1/(x+1), Z] is normalized to zero
    log-free x**l coefficient (Z held formal). Otherwise use the exact
    horizon quadrature normalized by y'(1)=0. These gauges differ by a
    multiple of the unique regular homogeneous tide, not the singular branch.
    """
    if l < 0:
        raise ValueError(f"Negative multipole l={l}")
    source = _clean(source)
    horizon = _horizon_laurent(source, 0)
    y0 = -horizon.get(-1, ZERO) / 2
    if (
        any(c != ZERO for j, c in horizon.items() if j < -1)
        or _clean(horizon.get(0, ZERO) - (1 - l * (l + 1)) * y0) != ZERO
    ):
        raise ValueError(f"No analytic horizon solution of L_{l} y = S: {horizon}")
    tide = _regular_tide(l)
    elementary = _solve_laurent_log(l, source, tide)
    if elementary is not None:
        result = RadialSolution(elementary, True)
    else:
        # The checked compatibility implies S-L[y0]=O(x-1). Since T has a
        # simple zero, inner=O((x-1)^3) and the outer integrand is analytic.
        rem = _clean(source - apply_L(l, y0))
        if rem == ZERO:
            result = RadialSolution(y0, True)
        else:
            inner = _register_primitive(_clean(tide * rem))
            outer = _register_primitive(_clean(inner / (_P * tide**2)))
            result = RadialSolution(_clean(y0 + tide * outer), False)
    residual = _clean(apply_L(l, result.expr) - source)
    assert residual == ZERO, f"Exact L_{l} radial residual: {residual}"
    return result


def radial_quadratures(expr: sr.Expr) -> dict[sr.Expr, sr.Expr]:
    """Return the transitive integrands of the atoms in expr, dependencies first.

    Each mapping q -> f denotes q(x)=integral from 1 to x of f(t) dt,
    with X, Z and earlier atoms evaluated at t in the integrand.
    """
    found: dict[sr.Expr, sr.Expr] = {}

    def visit(value: sr.Expr) -> None:
        for atom in value.free_symbols():
            if atom in _PRIMITIVES and atom not in found:
                visit(_PRIMITIVES[atom])
                found[atom] = _PRIMITIVES[atom]

    visit(expr)
    return found


def _regular_tide(l: int) -> sr.Expr:
    if l == 0:
        return _H / _T
    if l == 1:
        return _H * (X + 2) / _T
    return T_poly(l)


def _solve_laurent_log(l: int, source: sr.Expr, tide: sr.Expr) -> sr.Expr | None:
    if set(source.free_symbols()) - {X, Z}:
        return None
    lift = _clean(_H * source)
    if _denominator_order_at_horizon(lift)[0]:
        return None
    lift = -lift.subs({X: ONE}) / 2
    coefficients = _laurent_coefficients(_clean((source - apply_L(l, lift)) / _H))
    if coefficients is None:
        return None
    if not coefficients:
        return _clean(lift - (lift.subs({Z: ZERO}) * tide if l == 0 else ZERO))

    # For y=lift+(x-1)F and t=x+1, L[(x-1)t^k c(Z)]/(x-1)
    # is t^k A(k+D)c + t^(k-1) B(k+D)c, D=d/dZ,
    # A(s)=(s-l+1)(s+l+2), B(s)=2(1-s^2). Off resonance the
    # polynomial operators are invertible, giving finite Laurent support.
    first = max(max(coefficients), l - 1)
    last = min(min(coefficients) + 1, -1)
    free = sr.Symbol("_radial_free")
    correction = ZERO
    terms: dict[int, sr.Expr] = {}
    for k in range(first, last - 1, -1):
        rhs = coefficients.get(k, ZERO) - correction
        roots = (k - l + 1, k + l + 2)
        if 0 in roots:
            a = roots[0] or roots[1]
            terms[k] = _solve_z_linear(0, _solve_z_linear(a, rhs))
            if k == -l - 2:
                terms[k] += free
        else:
            terms[k] = _solve_z_linear(roots[0], _solve_z_linear(roots[1], rhs))
        v = terms[k]
        dv = sr.diff(v, Z)
        correction = sr.expand(2 * ((1 - k * k) * v - 2 * k * dv - sr.diff(dv, Z)))

    bottom = sr.expand(correction - coefficients.get(last - 1, ZERO))
    at_zero = bottom.subs({free: ZERO})
    sensitivity = sr.diff(bottom, free)
    if sensitivity != ZERO:
        a, b = at_zero, sensitivity
        while b.subs({Z: ZERO}) == ZERO:
            a, b = sr.diff(a, Z), sr.diff(b, Z)
        free_value = _clean(-a.subs({Z: ZERO}) / b.subs({Z: ZERO}))
    else:
        free_value = ZERO
    if _clean(bottom.subs({free: free_value})) != ZERO:
        return None

    terms = {k: v.subs({free: free_value}) for k, v in terms.items()}
    # Fix the regular freedom in the x-basis, not the shifted t-basis.
    gauge = lift.subs({Z: ZERO}) if l == 0 else ZERO
    for k, v in terms.items():
        if k >= 0:
            gauge += ((comb(k, l - 1) if l else 0) - comb(k, l)) * v.subs({Z: ZERO})
        elif k == -1 and l == 0:
            gauge += v.subs({Z: ZERO})
    return _clean(
        lift + _H * sum((_T**k * v for k, v in terms.items()), ZERO) - gauge * tide
    )


def _laurent_coefficients(expr: sr.Expr) -> dict[int, sr.Expr] | None:
    """Read exact coefficients in powers of t=x+1; None means outside Q[t,t^-1,Z]."""
    if expr == ZERO:
        return {}
    if set(expr.free_symbols()) - {X, Z}:
        return None
    quotient = expr.subs({X: X - ONE}).to_rational_polynomial([X, Z])
    den = quotient.denominator
    if den.term_count != 1 or den.degree(Z) != 0:
        return None
    shift = den.degree(X)
    numerator = quotient.numerator.to_expr()
    result: dict[int, sr.Expr] = {}
    j = 0
    while numerator != ZERO:
        value = numerator.subs({X: ZERO}) / factorial(j)
        if value != ZERO:
            result[j - shift] = value
        numerator = sr.diff(numerator, X)
        j += 1
    return result


def _solve_z_linear(a: int, rhs: sr.Expr) -> sr.Expr:
    """Polynomial inverse of a+d/dZ, with zero constant when a=0."""
    if a == 0:
        return sr.integrate(rhs, Z)
    term = rhs / a
    result = term
    while term != ZERO:
        term = -sr.diff(term, Z) / a
        result += term
    return sr.expand(result)


def _horizon_laurent(expr: sr.Expr, last: int) -> dict[int, sr.Expr]:
    """Physical Laurent jet, including the actual log and quadrature boundary values."""
    pole, den = _denominator_order_at_horizon(expr)
    if -pole > last:
        return {}
    position = {X: ONE, Z: RADIAL_LOG2}
    jets = {atom for atom in expr.free_symbols() if atom in _PRIMITIVES}
    horizon_den = _clean(den.subs(position | dict.fromkeys(jets, ZERO)))
    if horizon_den == ZERO:
        raise ValueError(f"Unresolved horizon pole in radial denominator: {den}")
    local_jets = {}
    for atom in jets:
        terms = _horizon_laurent(_PRIMITIVES[atom], pole + last - 1)
        assert all(k >= 0 or a == ZERO for k, a in terms.items())
        local_jets[atom] = sum(
            (a * _H ** (k + 1) / (k + 1) for k, a in terms.items() if k >= 0), ZERO
        )
    reg = _clean((_H**pole * expr).subs(local_jets))
    result = {}
    for j in range(pole + last + 1):
        result[j - pole] = _clean(reg.subs(position) / factorial(j))
        if j < pole + last:
            reg = radial_diff(reg)
    return result


def _denominator_order_at_horizon(expr: sr.Expr) -> tuple[int, sr.Expr]:
    den = expr.to_rational_polynomial().denominator.to_expr()
    probe = den
    pole = 0
    while probe.subs({X: ONE}) == ZERO:
        probe = sr.diff(probe, X)
        pole += 1
    return pole, _clean(den / _H**pole)


def _register_primitive(integrand: sr.Expr) -> sr.Expr:
    atom = sr.Symbol(f"radialQ{next(_PRIMITIVE_IDS)}")
    _PRIMITIVES[atom] = integrand
    return atom


@contextmanager
def log_derivatives():
    """Use the exterior total radial derivative in the read-only coefficient engine."""

    def mode_dx(mode):
        return CMode(mode.m, radial_diff(mode.re), radial_diff(mode.im))

    with patch.object(CMode, "dx", mode_dx):
        yield


def field_equations(target, fields):
    """Eight projected equations; restore the quartic term in the radial stress."""
    cropped = [PSeries(target, field.data) for field in fields]
    eqs = compute_field_equations(target, *cropped)
    if sum(target) == 4:
        b2 = cropped[1].mul(cropped[1])
        term = b2.mul(b2).scale(-sr.rational(32, 3) / _P**2)
        eqs["G_xx"] = eqs["G_xx"].add(term)
    return eqs


def solve_seed(tides, target, *, on_source=None):
    """Solve all harmonics of all submonomials through the specified order.

    Each independent perturbation variable has a single (E/B, ell, m) seed.
    on_source(key, ell, field, part, rhs) receives each scalar master source
    before inversion (part=0/1 is real/imaginary in the unnormalized Y basis).
    """
    if len(tides) != len(target) or not 1 <= sum(target) <= 4 or min(target) < 1:
        raise ValueError("need positive multiplicities whose sum is at most four")
    fields = tuple(PSeries(target) for _ in range(5))
    for i, (kind, ell, m) in enumerate(tides):
        if kind not in ("E", "B") or ell < 2 or abs(m) > ell:
            raise ValueError(f"invalid stationary tide {(kind, ell, m)}")
        key = tuple(int(i == j) for j in range(len(tides)))
        Y = unnorm_Y(ell, m)
        if kind == "E":
            fields[0].data[key] = Y.scale(T_poly(ell))
            fields[3].data[key] = Y.scale(linear_K_from_T(ell))
        else:
            fields[1].data[key] = Y.scale(T_poly(ell))
    with log_derivatives():
        for key in subkeys_of(target):
            n = sum(key)
            if n < 2:
                continue
            eqs = field_equations(key, fields)
            lmax = sum(k * ell for k, (_, ell, _) in zip(key, tides))
            m = sum(k * m0 for k, (_, _, m0) in zip(key, tides))
            if n == 2:
                modes = solve_order_n_key(key, eqs, lmax)
            else:
                modes = solve_all_harmonics(key, m, lmax, eqs, on_source)
            for f, v in zip(fields, modes):
                if not v.is_zero():
                    f.data[key] = v
            n_b = sum(k for k, (kind, _, _) in zip(key, tides) if kind == "B")
            if m == 0 and n_b % 2:
                _fix_nut_period(fields, key)
    return fields


def _fix_nut_period(fields, key):
    """Set the homogeneous magnetic monopole using the horizon twist period.

    On the smooth nonrotating lift F_up at the bolt is proportional to
    (1+K) exp(-2 phi) beta_x / sqrt(1+H2). A regular monopole (x-1)/(x+1)
    changes its spherical mean by precisely 1/2 in these reduced units.
    """

    def endpoint(field, factor=ONE):
        data = {}
        for sub, mode in PSeries(key, field.data).data.items():
            parts = []
            for val in (mode.re, mode.im):
                jet = _horizon_laurent(_clean(factor * val), 0)
                assert all(k >= 0 or c == ZERO for k, c in jet.items())
                parts.append(jet.get(0, ZERO))
            data[sub] = CMode(mode.m, *parts)
        return PSeries(key, data)

    phi, beta, h2, k, _ = fields
    one = PSeries.const(key, ONE)
    phi_h = endpoint(phi, -sr.integer(2))
    h2_h = endpoint(h2)
    ep = inv_sqrt = one
    pp = hp = one
    for n in range(1, sum(key) + 1):
        pp, hp = pp.mul(phi_h), hp.mul(h2_h)
        ep = ep.add(pp.scale(sr.rational(1, factorial(n))))
        inv_sqrt = inv_sqrt.add(hp.scale(sr.rational((-1) ** n * comb(2 * n, n), 4**n)))
    flux = one.add(endpoint(k)).mul(ep).mul(endpoint(beta, ONE / _H)).mul(inv_sqrt)
    re, im = project_u(flux.get(key), 0)
    if re != ZERO or im != ZERO:
        tide = -2 * _regular_tide(0)
        delta = CMode(0, _clean(re * tide), _clean(im * tide))
        beta.data[key] = beta.get(key).add(delta)


def solve_all_harmonics(key, m, lmax, eqs, on_source):
    out = [cm_zero(m) for _ in range(5)]
    for ell in range(abs(m), lmax + 1):
        Y = unnorm_Y(ell, m)
        sigma = {name: project_u(v.get(key), ell) for name, v in eqs.items()}
        for part in (0, 1):
            q = {name[2:]: terms[part] for name, terms in sigma.items()}
            if not any(val != ZERO for val in q.values()):
                continue

            def invert(field, source, ell=ell, part=part):
                source = _clean(source)
                if on_source is not None:
                    on_source(key, ell, field, part, source)
                return (
                    solve_L_horizon_regular(ell, source).expr
                    if source != ZERO
                    else ZERO
                )

            beta = invert("beta", -_P * q["beta"])
            phi, H, K, h = _polar_axial(ell, q, invert)
            for i, val in enumerate((phi, beta, H, K, h)):
                if val != ZERO:
                    term = Y.scale(val)
                    out[i] = out[i].add(term.mul_i() if part else term)
    return out


def _polar_axial(ell, q, invert):
    L = ell * (ell + 1)
    if ell < 2:
        assert q["xA_curl"] == ZERO and q["tfa"] == ZERO and q["tf"] == ZERO
        if ell == 0:
            H = _clean(radial_primitive(_clean(-X * q["tr"])) / X**2)
            phi = radial_primitive(_clean((X * radial_diff(H) + _P * q["xx"]) / 4))
        else:
            H = _clean(radial_primitive(_clean(-(X**2) * q["tr"])) / X**3)
            phi = _clean((X * H - _P * q["xA_div"]) / 4)
        return phi, H, ZERO, ZERO
    H = _clean(4 * q["tf"] / (L * (L - 2)))
    source = radial_diff(H) / 2 - X * H / _P + 2 * q["xA_div"] / L - _P * q["phi"]
    phi = invert("phi", source)
    Kp = _clean((X * H - 4 * phi) / _P - 2 * q["xA_div"] / L)
    K = _clean(
        (
            4 * X * Kp
            + _P * radial_diff(Kp)
            - X * radial_diff(H)
            - (sr.rational(L, 2) + 2) * H
            - q["tr"]
        )
        / (L - 2)
    )
    h = _clean(2 * _P * q["xA_curl"] / (L * (L - 2)))
    assert _clean(radial_diff(K) - Kp) == ZERO, (ell, "K derivative")
    assert _clean(sr.rational(L * (L - 2), 2) * radial_diff(h) + q["tfa"]) == ZERO
    return phi, H, K, h


def response_residue(ell, source):
    """Return the coefficient of D_l log(x) (Wr[T,D] = -1/(x²-1)).

    Remove the forced polynomial times the cubic growing log first. The
    remaining rational source has W' = T_l R; a simple pole at infinity
    determines the new logarithm independently of horizon data or finite T.
    """
    s1 = _clean(sr.diff(source, Z))
    if Z in s1.free_symbols():
        raise ValueError("a quartic source cannot contain squared cubic logs")
    y1 = solve_L_horizon_regular(ell, s1).expr if s1 != ZERO else ZERO
    if y1 != ZERO and (
        set(y1.free_symbols()) - {X}
        or y1.to_rational_polynomial().denominator.degree("x") > 0
    ):
        raise ValueError(
            "the forced growing log has no polynomial particular in this convention"
        )
    rem = _clean(source.subs({Z: ZERO}) - 2 * (X - ONE) * radial_diff(y1) - y1)
    return _clean(-_coefficient_inverse_x(_clean(T_poly(ell) * rem)))


def scalar_tail(ell, expr):
    """Ordinary x^(-ell-1) and log coefficients of an elementary raw profile.

    These are *not* subtracted Wilson coefficients. A quadrature-valued raw
    profile requires a separate finite-part integration and is not accepted.
    """
    if set(expr.free_symbols()) - {X, Z}:
        raise ValueError(
            "a finite raw tail cannot be read from anonymous quadrature symbols"
        )
    dz = sr.diff(expr, Z)
    if Z in dz.free_symbols():
        raise ValueError("this tail extractor expects at most one logarithm")

    def coef(f, p):
        return _coefficient_inverse_x(_clean(X ** (-p - 1) * f))

    q = expr.subs({Z: ZERO})
    k = coef(q, -ell - 1)
    if dz == ZERO:
        return k, ZERO
    r = _clean(dz).to_rational_polynomial([X])
    top = r.numerator.degree("x") - r.denominator.degree("x")
    for j in range(1, top + ell + 2):
        k += sr.rational((-1) ** (j - 1), j) * coef(dz, j - ell - 1)
    return _clean(k), coef(dz, -ell - 1)


def _coefficient_inverse_x(expr):
    """[x^-1] of the Laurent germ of a rational function at infinity."""
    if expr == ZERO:
        return ZERO
    if set(expr.free_symbols()) - {X}:
        raise ValueError("residual source is not rational in x alone")
    frac = expr.to_rational_polynomial([X])
    n, d = frac.numerator.degree(), frac.denominator.degree()
    k = n - d + 1
    if k < 0:
        return ZERO
    z = sr.Symbol("inv_x")
    a = _clean(z**n * frac.numerator.to_expr().subs({X: ONE / z}))
    b = _clean(z**d * frac.denominator.to_expr().subs({X: ONE / z}))

    def coeff(poly, i):
        return poly.coeff(z, i)

    den = [coeff(b, j) for j in range(min(k, d) + 1)]
    c = []
    for i in range(k + 1):
        c.append(
            _clean(
                (coeff(a, i) - sum(den[j] * c[i - j] for j in range(1, min(i, d) + 1)))
                / den[0]
            )
        )
    return c[-1]


SEEDS = {
    "electric": ((("E", 2, 1), ("E", 3, -1)), (3, 1), 3),
    "mixed": ((("E", 2, 1), ("B", 2, -1)), (3, 1), 2),
    "mixed-reciprocal": ((("E", 2, 1), ("B", 2, -2)), (3, 1), 2),
    "electric-reciprocal": ((("E", 2, 1), ("E", 3, -2)), (3, 1), 3),
    "mixed-polar": ((("E", 2, 1), ("B", 2, -1)), (2, 2), 2),
    "magnetic-four": ((("B", 2, 1), ("B", 2, -1)), (2, 2), 2),
    "magnetic-four-zonal": ((("B", 2, 0),), (4,), 2),
    "electric-four": ((("E", 2, 1), ("E", 2, -1)), (2, 2), 2),
    "electric-four-zonal": ((("E", 2, 0),), (4,), 2),
    "aligned": ((("E", 2, 2), ("E", 2, -2), ("B", 2, -2)), (2, 1, 1), 2),
}


def main():

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", choices=(*SEEDS, "angular-basis"))
    parser.add_argument(
        "--all-sources", action="store_true", help="print every scalar master source"
    )
    parser.add_argument(
        "--profiles", action="store_true", help="print the exact target radial profiles"
    )
    args = parser.parse_args()
    if args.seed == "angular-basis":
        for kind, ell in (("E", 3), ("B", 2)):
            for m in range(ell + 1):
                print(f"Axis probe {kind}{ell},{m}", flush=True)
                _run_channel((("E", 2, 0), (kind, ell, m)), (3, 1), ell, args)
            _run_channel(*SEEDS["electric" if kind == "E" else "mixed"], args)
    else:
        _run_channel(*SEEDS[args.seed], args, factor=2 if args.seed == "aligned" else 1)


def _run_channel(tides, target, out, args, factor=1):
    def show(key, ell, field, part, rhs):
        if rhs == ZERO:
            return
        if sum(key) == 3 and ell >= 2:
            weighted = _clean(T_poly(ell) * rhs)
            obstruction = _clean(sr.integrate(weighted, (X, -ONE, ONE)))
            print(f"cubic {key} {ell=} {field} {part=}: I={obstruction}", flush=True)
        if key == target and ell == out:
            dlog = factor * response_residue(ell, rhs)
            print(
                f"quartic {key} {ell=} {field} {part=}: D_l log(x) = {dlog}; x^(-l-1) log(x) = {_clean(dlog / (2 * ell + 1))}",
                flush=True,
            )
        if args.all_sources:
            print(f"S{key},{ell},{field},{part} = {rhs}", flush=True)

    fields = solve_seed(tides, target, on_source=show)
    for name, f in zip(("phi", "beta", "H2", "K", "h1"), fields):
        for i, radial in enumerate(project_u(f.get(target), out)):
            # For the aligned m=0 result the conjugate doubles the real part.
            if radial == ZERO or (factor == 2 and i == 1):
                continue
            y = _clean(factor * radial)
            if args.profiles:
                print(
                    f"{name} l={out} part={i}: {y}; integrals = {radial_quadratures(y)}"
                )
            if not radial_quadratures(y):
                finite, log_coeff = scalar_tail(out, y)
                print(
                    f"{name} l={out} part={i}: raw x^(-l-1)={finite}; log coefficient={log_coeff}"
                )


if __name__ == "__main__":
    main()
