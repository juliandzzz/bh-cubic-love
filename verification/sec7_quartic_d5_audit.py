"""Verify quartic tidal seeds using unprojected 3D Einstein–Ernst equations."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path

import symrs as sr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ernst_perturb import ONE, ZERO, CMode, T_poly, U, X, project_u, unnorm_Y
from quartic_d5 import (
    RADIAL_LOG2,
    SEEDS,
    Z,
    radial_quadratures,
    response_residue,
    scalar_tail,
    solve_L_horizon_regular,
    solve_seed,
)
from solver import Key, PSeries, subkeys_of

Fields = tuple[PSeries, PSeries, PSeries, PSeries, PSeries]
Matrix = list[list[PSeries]]
D = X**2 - ONE
W = ONE - U**2
AXES = range(3)
PAIRS = tuple(combinations_with_replacement(AXES, 2))


def main() -> None:
    seeds = {
        **SEEDS,
        "cubic-log": ((("E", 2, 1), ("B", 2, 0)), (2, 1), 2),
        "quartic-stress": ((("B", 2, 1),), (4,), 4),
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "seed", choices=(*seeds, "response-controls", "aligned-cubic", "angular-basis")
    )
    args = parser.parse_args()
    if args.seed == "response-controls":
        _verify_response_controls()
        _verify_angular_ranks()
        print(
            "response-controls: finite and nonzero running tails; exact quadrature horizon germ"
        )
        return
    if args.seed == "aligned-cubic":
        _verify_aligned_cubic()
        print(
            "aligned-cubic: polynomial in all five fields at all cubic species/Fourier keys"
        )
        return
    if args.seed == "angular-basis":
        _verify_angular_basis()
        return
    tides, target, ell = seeds[args.seed]
    fields = solve_seed(tides, target)
    verify_residuals(fields)
    verify_horizon(fields)
    if args.seed == "cubic-log":
        _verify_cubic_log_reference(fields[1].get(target))
    finite = {
        "electric": Fraction(-477344, 353925),
        "mixed": Fraction(-12304, 693),
        "mixed-polar": Fraction(-29504, 385),
        "electric-reciprocal": Fraction(1290464, 353925),
        "mixed-reciprocal": Fraction(3200, 99),
        "aligned": Fraction(0),
        "electric-four": Fraction(0),
        "electric-four-zonal": Fraction(0),
        "magnetic-four": Fraction(0),
        "magnetic-four-zonal": Fraction(0),
    }
    if args.seed in finite:
        magnetic = (
            sum(n for n, (kind, _, _) in zip(target, tides, strict=True) if kind == "B")
            % 2
        )
        tails = _verify_scalar_tails(fields[magnetic].get(target), ell, args.seed)
        if args.seed == "aligned":
            tails = (2 * tails[0], ZERO)
        expected = finite[args.seed]
        assert tails == (sr.rational(expected.numerator, expected.denominator), ZERO), (
            args.seed,
            tails,
        )
    metric_tails = {
        "electric": (sr.rational(1320448, 3893175), sr.rational(3369472, 2335905)),
        "mixed-polar": (sr.rational(53248, 2475), sr.rational(9536512, 121275)),
    }
    if args.seed in metric_tails:
        for field, raw in zip(fields[2:4], metric_tails[args.seed], strict=True):
            assert _verify_scalar_tails(field.get(target), ell, args.seed) == (
                raw,
                ZERO,
            )
    print(
        f"{args.seed}: all eight raw equations and horizon conditions pass through order {sum(target)}"
    )


def einstein_ernst(fields: Fields) -> dict[str, PSeries]:
    """Return the two scalar and six raw coordinate residuals, not projections."""
    phi, beta, h2, k, h1 = fields
    perturbation, inverse = _metric(h2, k, h1)
    target = phi.target
    one = PSeries.const(target, ONE)
    zero = PSeries(target)
    background = _background_connection(target)
    delta = _connection_difference(perturbation, inverse, background)

    dphi = [_derivative(phi, i) for i in AXES]
    dphi[0] = dphi[0].add(PSeries.const(target, ONE / D))
    dbeta = [_derivative(beta, i) for i in AXES]
    b2 = beta.mul(beta)
    b3 = b2.mul(beta)
    tanh2 = beta.scale(2).sub(b3.scale(Fraction(8, 3)))
    sinh4 = beta.scale(4).add(b3.scale(Fraction(32, 3)))
    cosh2sq = one.add(b2.scale(4)).add(b2.mul(b2).scale(Fraction(16, 3)))

    def inner(df: list[PSeries], dg: list[PSeries]) -> PSeries:
        return _sum(
            zero, (inverse[i][j].mul(df[i]).mul(dg[j]) for i in AXES for j in AXES)
        )

    def laplacian(df: list[PSeries]) -> PSeries:
        terms = []
        for i, j in PAIRS:
            hess = _derivative(df[j], i).sub(
                _sum(
                    zero,
                    (background[q][i][j].add(delta[q][i][j]).mul(df[q]) for q in AXES),
                )
            )
            terms.append(inverse[i][j].mul(hess).scale(1 if i == j else 2))
        return _sum(zero, terms)

    residuals = {
        "phi": laplacian(dphi).add(tanh2.mul(inner(dbeta, dphi)).scale(4)),
        "beta": laplacian(dbeta).sub(sinh4.mul(inner(dphi, dphi))),
    }
    for i, j in PAIRS:
        ricci = _ricci_component(delta, background, i, j)
        if (i, j) == (0, 0):
            ricci = ricci.add(PSeries.const(target, 2 / D**2))
        stress = cosh2sq.mul(dphi[i]).mul(dphi[j]).add(dbeta[i].mul(dbeta[j])).scale(2)
        residuals["xup"[i] + "xup"[j]] = ricci.sub(stress)
    return residuals


def verify_residuals(fields: Fields) -> None:
    """Check every formal-log coefficient at every amplitude subkey exactly."""
    for name, residual in einstein_ernst(fields).items():
        for key, coeff in _coefficients(residual):
            assert coeff.simplify().is_zero(), (name, key, coeff)


def verify_horizon(fields: Fields) -> None:
    """Check smoothness of the nonrotating 4D lift and its twist period.

    With β,h₁=O(x−1), the KK shift strength is analytic: a=O((x−1)²),
    √det(γ)=O(x−1), and γ⁻¹da=O(x−1) componentwise. The common
    redshift residue fixes the single ingoing time shift that cancels
    the radial metric pole. The closed twist two-form then admits a
    smooth KK potential globally on the horizon spheres iff its period
    is zero.
    """
    for field in fields:
        for _, mode in _coefficients(field):
            # Restore the full (1−u²)^(|m|/2) factor of a smooth Fourier mode.
            regular = mode.scale(W ** (-(abs(mode.m) // 2)))
            for part in (regular.re, regular.im):
                if part != ZERO:
                    den = part.to_rational_polynomial().denominator.to_expr()
                    assert U not in den.free_symbols(), ("angular pole", mode)

    phi, beta, h2, k, h1 = fields
    target = phi.target
    one = PSeries.const(target, ONE)
    phi_factor = _exp4(_at_horizon(phi).scale(-2))
    h2_hor = _at_horizon(h2)
    k_hor = _at_horizon(k)
    beta_slope = _at_horizon(beta.scale(ONE / (X - ONE)))
    _at_horizon(h1.scale(ONE / (X - ONE)))
    sqrt_h = _sqrt4(h2_hor)

    # The residue of the EF time shift must be independent of angle.
    ef_residue = sqrt_h.mul(phi_factor)
    ef_u, ef_p = ef_residue.du(), ef_residue.dp()
    for key in subkeys_of(target):
        assert ef_u.get(key).is_zero() and ef_p.get(key).is_zero(), (
            "angle-dependent EF residue",
            key,
            ef_residue.get(key),
        )

    # In orientation dx∧du∧dvarphi, F_up|_h = -16 (1+K_h) e^(-2phi_h)
    # times beta_slope / sqrt(1+H2_h); the common factor does not affect periods.
    flux = one.add(k_hor).mul(phi_factor).mul(beta_slope).mul(sqrt_h.inv())
    for key, mode in _coefficients(flux):
        if mode.m == 0:
            for part in (mode.re, mode.im):
                period = sr.integrate(part, U)
                assert _clean(period.subs({U: ONE}) - period.subs({U: -ONE})) == ZERO, (
                    "nonzero NUT period",
                    key,
                    mode,
                )


def _metric(h2: PSeries, k: PSeries, h1: PSeries) -> tuple[Matrix, Matrix]:
    """Build δg and invert γ by its angular block Schur complement."""
    target = k.target
    one = PSeries.const(target, ONE)
    zero = PSeries(target)
    angular = (D / W, D * W)
    x_u, x_p = h1.dp().scale(1 / W), h1.du().scale(-W)
    delta = [
        [h2, x_u, x_p],
        [x_u, k.scale(angular[0]), zero],
        [x_p, zero, k.scale(angular[1])],
    ]
    kinv = one.add(k).inv()
    inverse_angular = [kinv.scale(1 / g) for g in angular]
    su, sp = x_u.mul(inverse_angular[0]), x_p.mul(inverse_angular[1])
    lapse_inv = one.add(h2).sub(x_u.mul(su)).sub(x_p.mul(sp)).inv()
    iu, ip = lapse_inv.mul(su), lapse_inv.mul(sp)
    mixed = iu.mul(sp)
    inverse = [
        [lapse_inv, -iu, -ip],
        [-iu, inverse_angular[0].add(iu.mul(su)), mixed],
        [-ip, mixed, inverse_angular[1].add(ip.mul(sp))],
    ]
    return delta, inverse


def _background_connection(target: Key) -> list[Matrix]:
    out = [[[PSeries(target) for _ in AXES] for _ in AXES] for _ in AXES]
    for q, i, j, e in (
        (0, 1, 1, -X / W),
        (0, 2, 2, -X * W),
        (1, 0, 1, X / D),
        (1, 1, 1, U / W),
        (1, 2, 2, U * W),
        (2, 0, 2, X / D),
        (2, 1, 2, -U / W),
    ):
        out[q][i][j] = out[q][j][i] = PSeries.const(target, e)
    return out


def _connection_difference(
    g: Matrix, inverse: Matrix, bg: list[Matrix]
) -> list[Matrix]:
    """C = Γ(γ)−Γ̄ = γ⁻¹ · (∂δg symmetrized/2 − Γ̄·δg)."""
    zero = PSeries(g[0][0].target)
    dg = [[[_derivative(g[i][j], k) for j in AXES] for i in AXES] for k in AXES]
    out = [[[zero for _ in AXES] for _ in AXES] for _ in AXES]
    for i, j in PAIRS:
        first_kind = [
            dg[i][s][j]
            .add(dg[j][i][s])
            .sub(dg[s][i][j])
            .scale(Fraction(1, 2))
            .sub(_sum(zero, (bg[q][i][j].mul(g[q][s]) for q in AXES)))
            for s in AXES
        ]
        for q in AXES:
            out[q][i][j] = out[q][j][i] = _sum(
                zero, (inverse[q][s].mul(first_kind[s]) for s in AXES)
            )
    return out


def _ricci_component(c: list[Matrix], bg: list[Matrix], i: int, j: int) -> PSeries:
    """Compute R_ij − R̄_ij by expanding the connection difference."""
    out = PSeries(c[0][0][0].target)
    for k in AXES:
        out = out.add(_derivative(c[k][i][j], k)).sub(_derivative(c[k][i][k], j))
        for l in AXES:
            out = out.add(bg[k][k][l].add(c[k][k][l]).mul(c[l][i][j]))
            out = out.add(c[k][k][l].mul(bg[l][i][j]))
            out = out.sub(bg[k][j][l].add(c[k][j][l]).mul(c[l][i][k]))
            out = out.sub(c[k][j][l].mul(bg[l][i][k]))
    return out


def _derivative(f: PSeries, i: int) -> PSeries:
    if i != 0:
        return f.deriv(i)

    def radial(e: sr.Expr) -> sr.Expr:
        rates = {Z: ONE / (X + ONE), **radial_quadratures(e)}
        return _clean(
            sr.diff(e, X)
            + sum(
                (
                    sr.diff(e, atom) * rates[atom]
                    for atom in rates.keys() & set(e.free_symbols())
                ),
                ZERO,
            )
        )

    return PSeries(
        f.target,
        {key: CMode(v.m, radial(v.re), radial(v.im)) for key, v in _coefficients(f)},
    )


def _coefficients(series: PSeries) -> Iterable[tuple[Key, CMode]]:
    for key in subkeys_of(series.target):
        mode = series.get(key)
        if not mode.is_zero():
            yield key, mode


def _clean(e: sr.Expr) -> sr.Expr:
    return sr.cancel(e, conditions=False) if e != ZERO else ZERO


def _sum(zero: PSeries, terms: Iterable[PSeries]) -> PSeries:
    out = zero
    for term in terms:
        out = out.add(term)
    return out


def _at_horizon(series: PSeries) -> PSeries:
    """Evaluate exact Taylor germs; reject any residual pole at x=1."""

    def evaluate(e: sr.Expr) -> sr.Expr:
        return _horizon_jet(e, 0)[0]

    return PSeries(
        series.target,
        {
            key: CMode(v.m, evaluate(v.re), evaluate(v.im))
            for key, v in _coefficients(series)
        },
    )


@cache
def _horizon_jet(expr: sr.Expr, last: int) -> tuple[sr.Expr, ...]:
    """Use finite Taylor substitution and power-series division, not radial_diff."""
    if expr == ZERO:
        return (ZERO,) * (last + 1)
    rational = _clean(expr).to_rational_polynomial()
    num, den = rational.numerator.to_expr(), rational.denominator.to_expr()
    assert set(den.free_symbols()) <= {X, U}, ("nonrational radial denominator", den)
    order = 0
    shifted = den
    while _clean(shifted.subs({X: ONE})) == ZERO:
        order += 1
        shifted = sr.diff(shifted, X)
    degree = max(last + order, order - 1, 0)
    h = X - ONE
    z_jet = RADIAL_LOG2 + sum(
        (h**j * sr.rational((-1) ** (j - 1), j * 2**j) for j in range(1, degree + 1)),
        ZERO,
    )
    rates = radial_quadratures(num)
    symbols = set(num.free_symbols())
    assert symbols <= {X, U, Z, RADIAL_LOG2} | rates.keys(), (
        "unknown radial symbols",
        symbols,
    )
    atoms = {}
    for atom, integrand in rates.items():
        if atom in symbols:
            values = _horizon_jet(integrand, degree - 1)
            atoms[atom] = sum((a * h**j / j for j, a in enumerate(values, 1)), ZERO)
    num = num.subs({Z: z_jet, **atoms})
    numerator = _taylor(num, degree)
    assert all(c == ZERO for c in numerator[:order]), (
        "horizon pole",
        expr,
        numerator[:order],
    )
    denominator = _taylor(den, degree)[order:]
    result = []
    for j in range(last + 1):
        prior = sum((denominator[k] * result[j - k] for k in range(1, j + 1)), ZERO)
        result.append(_clean((numerator[j + order] - prior) / denominator[0]))
    return tuple(result)


def _taylor(expr: sr.Expr, degree: int) -> list[sr.Expr]:
    result = []
    for j in range(degree + 1):
        result.append(_clean(expr.subs({X: ONE}) / factorial(j)))
        if j != degree:
            expr = sr.diff(expr, X)
    return result


def _exp4(pert: PSeries) -> PSeries:
    out = term = PSeries.const(pert.target, ONE)
    for n in range(1, 5):
        term = term.mul(pert).scale(Fraction(1, n))
        out = out.add(term)
    return out


def _sqrt4(pert: PSeries) -> PSeries:
    out = term = PSeries.const(pert.target, ONE)
    for n in range(1, 5):
        term = term.mul(pert).scale(Fraction(3 - 2 * n, 2 * n))
        out = out.add(term)
    return out


def _verify_angular_ranks() -> None:
    """The zonal rows cover all even-J reduced responses in both sectors."""

    def p(j):
        return _clean(unnorm_Y(j, 0).re)

    assert (
        sr.expand(
            p(2) ** 3
            - sum(
                c * p(j)
                for c, j in zip(
                    (
                        sr.rational(2, 35),
                        sr.rational(3, 7),
                        sr.rational(108, 385),
                        sr.rational(18, 77),
                    ),
                    (0, 2, 4, 6),
                    strict=True,
                )
            )
        )
        == ZERO
    )
    for ell, determinant in ((2, sr.rational(-5, 21)), (3, sr.rational(98, 1287))):
        rows = []
        for m in range(ell + 1):
            poly = sr.diff(p(ell), U, m) if m else p(ell)
            norm = sr.rational(
                (2 * ell + 1) * factorial(ell - m), 2 * factorial(ell + m)
            )
            rows.append(
                [
                    norm * sr.integrate(_clean(W**m * poly**2 * p(j)), (U, -ONE, ONE))
                    for j in range(0, 2 * ell + 1, 2)
                ]
            )
        assert sr.Matrix(rows).det() == determinant


def _verify_angular_basis() -> None:
    for kind, ell in (("E", 3), ("B", 2)):
        for m in range(ell + 1):
            label = f"E₂₀³ × {kind}{ell},{m}"
            fields = solve_seed((("E", 2, 0), (kind, ell, m)), (3, 1))
            verify_residuals(fields)
            verify_horizon(fields)
            _verify_scalar_tails(fields[int(kind == "B")].get((3, 1)), ell, label)
            print(f"{label}: exact residuals, horizon, scalar log=0", flush=True)
    for label, scalar_idx in (("electric", 0), ("mixed", 1)):
        tides, target, ell = SEEDS[label]
        fields = solve_seed(tides, target)
        verify_residuals(fields)
        verify_horizon(fields)
        _verify_scalar_tails(fields[scalar_idx].get(target), ell, label)
        print(f"{label}: exact residuals, horizon, scalar log=0", flush=True)


def _verify_scalar_tails(mode: CMode, ell: int, name: str) -> tuple[sr.Expr, sr.Expr]:
    finite = []
    for part in project_u(mode, ell):
        direct = _tail_at_infinity(part, ell + 1)
        assert direct == scalar_tail(ell, part), (name, direct, part)
        assert direct[1] == ZERO, (name, "nonzero scalar running tail", direct)
        finite.append(direct[0])
    return finite[0], finite[1]


def _tail_at_infinity(expr: sr.Expr, power: int) -> tuple[sr.Expr, sr.Expr]:
    """Taylor expand after x=1/q, keeping ln x and ln(1+q) separate."""
    assert set(expr.free_symbols()) <= {X, Z}, ("expected elementary scalar", expr)
    q = sr.Symbol("inverseRadiusVerify")
    rat = expr.subs({Z: ZERO})
    log = _clean(expr.subs({Z: ONE}) - rat)
    assert _clean(expr - rat - log * Z) == ZERO, ("nonlinear log", expr)
    reg_rat, reg_log = (_clean(e.subs({X: ONE / q})) for e in (rat, log))
    poles = []
    for e in (reg_rat, reg_log):
        den = e.to_rational_polynomial().denominator.to_expr()
        pole = 0
        while den.subs({q: ZERO}) == ZERO:
            pole += 1
            den = sr.diff(den, q)
        poles.append(pole)
    shift = max(poles)
    degree = power + shift
    log1pq = sum(
        (sr.rational((-1) ** (k - 1), k) * q**k for k in range(1, degree + 1)), ZERO
    )
    reg_rat, reg_log = (_clean(e * q**shift) for e in (reg_rat, reg_log))

    def coeff(e: sr.Expr) -> sr.Expr:
        poly = sr.series(e, q, 0, degree).without_conditions()
        return _clean(poly.coeff(q, degree))

    return coeff(_clean(reg_rat + reg_log * log1pq)), coeff(reg_log)


def _verify_aligned_cubic() -> None:
    """Regroup independent Fourier amplitudes for E=B=Y₂₂+Y₂,₋₂."""
    modes = (("E", 2, 2), ("E", 2, -2), ("B", 2, 2), ("B", 2, -2))
    for n_e in range(4):
        n_b = 3 - n_e
        # The omitted negative modes are the conjugates. All coefficients
        # and boundary prescriptions are real in the paired ±m convention.
        for m, n_plus in ((2, 2), (6, 3)):
            total = [CMode(m, ZERO, ZERO) for _ in range(5)]
            for e_plus in range(n_e + 1):
                b_plus = n_plus - e_plus
                if not 0 <= b_plus <= n_b:
                    continue
                powers = (e_plus, n_e - e_plus, b_plus, n_b - b_plus)
                tides, target = zip(
                    *(
                        (mode, power)
                        for mode, power in zip(modes, powers, strict=True)
                        if power
                    ),
                    strict=True,
                )
                fields = solve_seed(tides, target)
                total = [
                    prior.add(field.get(target))
                    for prior, field in zip(total, fields, strict=True)
                ]
            # When the ± amplitudes are identified, each distinct monomial
            # contributes once; its multinomial multiplicity is already solved.
            for name, mode in zip(("phi", "beta", "H2", "K", "h1"), total, strict=True):
                for part in (mode.re, mode.im):
                    if part != ZERO:
                        assert set(part.free_symbols()) <= {X, U}, (
                            n_e,
                            n_b,
                            m,
                            name,
                            part,
                        )
                        den = part.to_rational_polynomial().denominator.to_expr()
                        assert not den.free_symbols(), (n_e, n_b, m, name, part)


def _verify_response_controls() -> None:
    # For T₂=x²−1, T₂S=(x−1)²/(x+1)=x−3+4/(x+1). The Wronskian
    # convention therefore gives −4 D₂ log(x), a nonzero running control.
    source = (X - ONE) / (X + ONE) ** 2
    assert response_residue(2, source) == -4
    tide3 = X * D
    forced_log = 6 * tide3 * Z + 2 * (X - ONE) * sr.diff(tide3, X) + tide3
    assert response_residue(2, source + forced_log) == -4

    # D Z contributes 1/5−1/3 to the finite x⁻³ coefficient; the decaying
    # prefactor has leading x⁻³ and hence contributes +2 finite, +1 log.
    decaying = (X - ONE) / (X + ONE) ** 4
    assert scalar_tail(2, D * Z + decaying * (Z + 2)) == (sr.rational(28, 15), ONE)
    assert _tail_at_infinity(D * Z + decaying * (Z + 2), 3) == (
        sr.rational(28, 15),
        ONE,
    )

    # With S=(x−1)/(x+2), inner ∼ 2(x−1)³/9 and P*T₂² ∼ 8(x−1)³.
    # The normalized nested quadrature has leading y ∼ (x−1)²/18.
    y = solve_L_horizon_regular(2, (X - ONE) / (X + 2))
    assert not y.elementary and len(radial_quadratures(y.expr)) == 2
    assert _horizon_jet(y.expr / (X - ONE) ** 2, 0) == (sr.rational(1, 18),)


def _verify_cubic_log_reference(beta: CMode) -> None:
    """Existing normalized E₂,₁² B₂,₀ result, sensitive to the cubic log chain."""
    expected = (
        unnorm_Y(2, 2)
        .scale(sr.rational(304, 105) * T_poly(2))
        .add(
            unnorm_Y(4, 2).scale(-sr.rational(16, 165) * T_poly(4)),
        )
    )
    assert beta.m == 2
    assert _clean(sr.diff(beta.re, Z) - expected.re) == ZERO
    assert _clean(sr.diff(beta.im, Z) - expected.im) == ZERO


if __name__ == "__main__":
    main()
