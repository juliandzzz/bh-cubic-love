"""Exact endpoint-residue, homogeneous-insertion and matching checks at degree five."""

from __future__ import annotations

import sys
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial
from pathlib import Path
from unittest.mock import patch

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import quartic_d5 as gr
from ernst_perturb import T_poly, U, Y_norm_sq, unnorm_Y
from general_multipole import obstruction
from quartic_d5 import ONE, ZERO, X, Z, _clean, project_u, sr
from solver import PSeries

P = X**2 - ONE
W = sr.Symbol("log_horizon_ratio")  # log((x+1)/(x-1)), not log(x+1).
MATCHING = {"electric", "electric-reciprocal", "mixed", "mixed-polar"}
CHANNELS = (
    ("electric", *gr.SEEDS["electric"]),
    ("electric-reciprocal", *gr.SEEDS["electric-reciprocal"]),
    ("mixed", *gr.SEEDS["mixed"]),
    ("mixed-polar", *gr.SEEDS["mixed-polar"]),
    ("low-magnetic", (("E", 2, 1), ("E", 3, -2), ("B", 2, 0)), (2, 1, 1), 3),
    ("22334", (("E", 2, 1), ("E", 3, 1)), (2, 2), 4),
    ("23333", (("E", 2, 0), ("E", 3, 1)), (1, 3), 3),
)


def main():
    assert gr.response_residue(2, (X - ONE) / (X + ONE) ** 2) == -4
    check_affine_feedback()
    check_physical_feedback()
    check_clean_seeds()
    check_axial_and_crossed_sources()
    check_clean_profiles()
    totals = {}
    for name, tides, key, ell in CHANNELS:
        cubic, full = full_response(tides, key, ell)
        dressed = [ZERO, ZERO]
        for sub, k, species, I in cubic:
            n = next(i for i, (a, b) in enumerate(zip(key, sub, strict=True)) if a != b)
            m = sum(power * tide[2] for power, tide in zip(sub, tides, strict=True))
            if name not in MATCHING:
                continue
            h, proper_k = insertion(tides[n], (species, k, m), ell)
            weighted = tuple(_clean(I * c / 2) for c in (h, proper_k))
            dressed = [a + b for a, b in zip(dressed, weighted, strict=True)]
            print(
                f"  {name} subkey={sub} {species}{k},{m} I={I}: (H,K)={weighted}",
                flush=True,
            )
        if name in MATCHING:
            assert all(
                _clean(a - b) == ZERO for a, b in zip(full[:2], dressed, strict=True)
            ), (name, full, dressed)
        totals[name] = full
        print(
            f"PASS {name}: weighted remainder polynomial, nonzero cubic I={len(cubic)}; raw (H,K,K_next)={full}",
            flush=True,
        )
    a, b = totals["electric"], totals["electric-reciprocal"]
    assert a[:2] == (sr.rational(1320448, 3893175), sr.rational(3369472, 2335905))
    assert b[:2] == (sr.rational(-1125376, 1297725), sr.rational(-231046144, 58397625))
    assert totals["mixed-polar"][:2] == (
        sr.rational(53248, 2475),
        sr.rational(9536512, 121275),
    )
    assert (a[2], b[2], totals["mixed-polar"][2]) == (
        sr.rational(-383648, 196625),
        sr.rational(376544, 70785),
        sr.rational(-123664, 1155),
    )
    assert all(10 * u != v for u, v in zip(a[:2], b[:2], strict=True))
    print(
        "PASS independent dressed insertions; full metric reciprocity fails before subtraction"
    )


def full_response(tides, key, ell):
    cubic = []
    tested = 0

    def record(sub, rank, field, part, rhs):
        nonlocal tested
        if rhs == ZERO or rank < 2:
            return
        tide = T_poly(rank)
        if sum(sub) == 3:
            integ = _clean(tide * rhs)
            I = _clean(sr.integrate(integ, (X, -ONE, ONE)))
            if I != ZERO:
                assert part == 0
                cubic.append((sub, rank, "E" if field == "phi" else "B", I))
        if sub == key and rank == ell:
            s1 = _clean(sr.diff(rhs, Z))
            p = gr.solve_L_horizon_regular(rank, s1).expr if s1 != ZERO else ZERO
            assert polynomial(p)
            weighted = _clean(
                tide * (rhs.subs({Z: ZERO}) - 2 * (X - ONE) * gr.radial_diff(p) - p)
            )
            assert polynomial(weighted) and gr._coefficient_inverse_x(weighted) == ZERO
            tested += 1

    fields = gr.solve_seed(tides, key, on_source=record)
    assert tested and cubic
    if len(key) == 3:
        low = project_u(fields[1].get((1, 1, 1)), 1)[0]
        assert not polynomial(low) and polynomial(_clean((X + ONE) * low))
    for sub, k, species, _ in cubic:
        idx = 0 if species == "E" else 1
        y = project_u(fields[idx].get(sub), k)[0]
        alpha = _clean(sr.diff(y, Z) / T_poly(k))
        assert alpha != ZERO and not alpha.free_symbols()
        assert polynomial(_clean((X + ONE) * y.subs({Z: ZERO})))
    h, k = (project_u(f.get(key), ell)[0] for f in fields[2:4])
    out = [gr.scalar_tail(r, v) for r, v in ((ell, h), (ell, k), (ell + 1, k))]
    assert all(log == ZERO for _, log in out)
    return cubic, tuple(c for c, _ in out)


def polynomial(expr):
    return (
        not (set(expr.free_symbols()) - {X})
        and expr.to_rational_polynomial([X]).denominator.degree("x") <= 0
    )


def insertion(tide, decayer, ell):
    """Differentiate the GR equations with respect to a free cubic homogeneous coefficient."""
    k, a = decayer[1], tide[1]
    d = exact_decayer(k)
    q = direct_cross(tide, decayer, ell, d)
    L = ell * (ell + 1)
    h = _clean(4 * q["tf"] / (L * (L - 2)))
    same = tide[0] == decayer[0]
    s = (
        _clean(dx(h) / 2 - X * h / P + 2 * q["xA_div"] / L - P * q["phi"])
        if same
        else _clean(-P * q["beta"])
    )
    expected = scalar_kernel(tide, decayer, ell, d)
    assert _clean(s - expected) == ZERO and s != ZERO
    weighted = _clean(T_poly(ell) * s)
    assert polynomial(_clean(weighted.subs({W: ZERO})))
    assert polynomial(_clean(sr.diff(weighted, W)))
    assert _clean(weighted.subs({X: -X, W: -W}) - weighted) == ZERO
    assert coeff_germ(weighted, -1) == ZERO
    if not same:
        assert h == ZERO and q["xA_div"] == ZERO
        return ZERO, ZERO
    # For K at the odd metric power, only phi through x^(-ell) is needed;
    # a free quartic D_ell would first enter K one power later.
    phi = ZERO
    for j in range(a - k - 2, -ell - 1, -1):
        c = coeff_germ(_clean(s - lop(ell, phi)), j)
        eig = j * (j + 1) - L
        if eig:
            phi = _clean(phi + c * X**j / eig)
        else:
            assert c == ZERO
    power = -ell - 1
    kp = _clean((X * h - 4 * phi) / P - 2 * q["xA_div"] / L)
    return coeff_germ(h, power), _clean(coeff_germ(kp, power - 1) / power)


def check_axial_and_crossed_sources():
    # Opposite mixed orientation: the electric input, not the twist, decays.
    assert insertion(("B", 2, 1), ("E", 3, 1), 3) == (ZERO, ZERO)
    k, a, ell = 3, 2, 4
    f, g = exact_decayer(k), T_poly(a)
    yf, yg = unnorm_Y(k, 1), unnorm_Y(a, 1)
    bracket = project_u(yf.dp().mul(yg.du()).sub(yf.du().mul(yg.dp())), ell)[1]
    assert bracket != ZERO
    for species in ("E", "B"):
        q = direct_cross((species, a, 1), (species, k, 1), ell, f, part=1)
        wr = f * dx(g) - dx(f) * g
        assert _clean(q["xA_curl"] - 2 * bracket * wr) == ZERO
        assert _clean(q["tfa"] + 2 * bracket * dx(P * wr)) == ZERO
    print("PASS axial metric constraints and reversed EB insertion", flush=True)


def check_clean_profiles():
    from sec7_quartic_d5_audit import _verify_aligned_cubic

    _verify_aligned_cubic()
    for other in (("E", 3, 0), ("B", 2, 0)):
        for key in ((3, 1), (2, 2)):
            fields = gr.solve_seed((("E", 2, 0), other), key)
            for f in fields:
                for mode in f.data.values():
                    for v in (mode.re, mode.im):
                        den = v.to_rational_polynomial().denominator.to_expr()
                        assert not den.free_symbols()
                        assert set(v.free_symbols()) <= {X, U}
    print("PASS clean zonal full fields and grouped triaxial cubic fields", flush=True)


def direct_cross(tide, decayer, ell, d, *, part=0):
    # Relabel degrees (1,3) as the two multi-affine slots: extracting st
    # selects precisely the term linear in the cubic variation at order four.
    target = (1, 1)
    fields = [PSeries(target) for _ in range(5)]
    for (kind, k, m), key, y in ((tide, (1, 0), T_poly(tide[1])), (decayer, (0, 1), d)):
        Y = unnorm_Y(k, m)
        fields[int(kind == "B")].data[key] = Y.scale(y)
        if kind == "E":
            fields[3].data[key] = Y.scale(electric_metric(k, y))
    with patch.object(gr, "radial_diff", dx), gr.log_derivatives():
        eqs = gr.field_equations(target, fields)
    return {
        name[2:]: project_u(field.get(target), ell)[part] for name, field in eqs.items()
    }


def scalar_kernel(tide, decayer, ell, f):
    b, k, m = decayer
    c, a, n = tide
    g = T_poly(a)
    gaunt = project_u(unnorm_Y(k, m).mul(unnorm_Y(a, n)), ell)[0]
    A, B, L = k * (k + 1), a * (a + 1), ell * (ell + 1)
    if b != c:
        e, mag, j, Lb = (f, g, k, B) if b == "E" else (g, f, a, A)
        return _clean(
            gaunt
            * (4 * e * dx(mag) - Lb * electric_metric(j, e) * mag + 8 * dx(e) * mag)
        )
    h = 4 * ((A - B) ** 2 - L * (A + B)) * f * g / (L * (L - 2))
    v = -(A - B - L) * dx(f) * g - (B - A - L) * f * dx(g)
    master = dx(h) / 2 - X * h / P + 2 * v / L
    if b == "B":
        return _clean(gaunt * (master - 8 * dx(f * g)))
    return _clean(
        gaunt
        * (
            master
            + 4 * dx(f * g)
            - B * electric_metric(k, f) * g
            - A * electric_metric(a, g) * f
        )
    )


def electric_metric(k, y):
    j = k * (k + 1)
    return _clean(-4 * (dx(y) + 2 * X * y / P) / (j - 2))


def dx(y):
    return _clean(sr.diff(y, X) - 2 * sr.diff(y, W) / P)


def lop(k, y):
    return _clean(dx(P * dx(y)) - (k * (k + 1) + 4 / P) * y)


@cache
def exact_decayer(k):
    prev, q = W / 2, X * W / 2 - ONE
    for n in range(1, k):
        prev, q = q, _clean(((2 * n + 1) * X * q - n * prev) / (n + 1))
    t = T_poly(k)
    scale = sr.rational(2**k * factorial(k) ** 2, k * (k - 1) * factorial(2 * k))
    d = _clean(P * dx(dx(q)) / (scale * (k - 1) * k * (k + 1) * (k + 2)))
    v = electric_metric(k, d)
    assert lop(k, d) == ZERO and _clean(P * (t * dx(d) - dx(t) * d)) == -ONE
    assert _clean(P * dx(v) + 4 * d) == ZERO
    return d


def coeff_germ(f, power):
    """Coefficient in the true infinity germ, keeping all required terms of W."""
    q = _clean(sr.diff(f, W))
    assert W not in q.free_symbols()

    def ratcoef(r, j):
        return gr._coefficient_inverse_x(_clean(r * X ** (-j - 1)))

    out = ratcoef(f.subs({W: ZERO}), power)
    if q != ZERO:
        frac = q.to_rational_polynomial([X])
        top = frac.numerator.degree("x") - frac.denominator.degree("x")
        for j in range(1, top - power + 1, 2):
            out += sr.rational(2, j) * ratcoef(q, power + j)
    return _clean(out)


def check_affine_feedback():
    """A manufactured order-three Green test with a nonzero inner boundary defect."""
    beta0 = X * P
    beta1 = P * (ONE / 2 - X**2)
    z2 = beta0 * Z + (X - ONE) / 3 - P

    def jac(y):
        return _clean(gr.radial_diff(gr.radial_diff(y)) - 6 * y / P)

    assert jac(beta0) == ZERO and _clean(jac(beta1) + 6 * X * beta0 / P) == ZERO
    assert jac(z2) == 5 * X
    # R3=0, [F^-1]_1=-x/p: bare W(beta0,Z3) integral.
    integrand = _clean(-6 * X * beta0 * z2 / P)
    primitive = gr.radial_primitive(integrand)
    upper = primitive.subs({X: ONE, Z: gr.RADIAL_LOG2})
    # At t=0 every t^n log(t), n>0, has limit zero.
    lower = sr.expand(primitive.subs({X: -ONE}))
    assert Z not in lower.free_symbols()
    assert _clean(upper - lower) == sr.rational(2, 3)
    feedback = _clean(
        sr.diff(beta1, X).subs({X: -ONE}) * ((X - ONE) / 3 - P).subs({X: -ONE})
    )
    assert _clean(upper - lower + feedback) == ZERO
    assert _clean(sr.integrate(sr.expand(beta1 * 5 * X), (X, -ONE, ONE))) == ZERO
    print(
        "PASS affine p=3 Green coefficient: 2/3 - 2/3 = 0 (manufactured modal test)",
        flush=True,
    )


def check_physical_feedback():
    """Use the lower physical Hessian to evaluate the feedback in the p=3 identity."""
    from general_multipole import angular_overlap, crossing, spins
    from toda_mhv import _dx, _leg, _source, radial_channels

    test_product = unnorm_Y(2, 1).mul(unnorm_Y(2, -2))
    total = Fraction(0)
    for j, expected in ((2, Fraction(-41984, 525)), (4, Fraction(16384, 8085))):
        ranks = (2, 2, 2, j)
        lower = sum(
            angular_overlap(ranks, (1, 1, -1, -1), J)
            * crossing(ranks, k, J, pairing)
            * val
            for pairing, channel in enumerate(radial_channels(ranks))
            for k, val in channel.items()
            for J in spins(ranks)
        )
        lower /= 2  # Repeated self-dual background legs.
        assert lower == expected
        projection = Fraction(str(project_u(test_product, j)[0]))
        slope1 = projection * Fraction(str(_dx(_source(2, 2, j).lapse)(-1)))
        slope0 = Fraction(str(_dx(_leg(j).lapse)(-1)))
        total += expected * slope1 / slope0
    assert total == Fraction(782336, 5775)
    print(f"PASS physical Toda feedback [W(b1,Z2)] = {total}, not zero", flush=True)


def check_clean_seeds():
    """Diagonalize the real quadrupole before classifying cubic and finite maps."""
    a, b = sp.symbols("a b", real=True)
    modes = {-2: b, 0: a, 2: b}

    def matrix(kind, rank, j):
        mtx = sp.zeros(2 * j + 1, 2 * rank + 1)
        for i, k in combinations_with_replacement(modes, 2):
            for m in range(-rank, rank + 1):
                out = i + k + m
                if abs(out) > j:
                    continue
                rr = (kind, rank, m)
                tides = (("E", 2, i), rr) if i == k else (("E", 2, i), ("E", 2, k), rr)
                powers = (2, 1) if i == k else (1, 1, 1)
                re, im = obstruction(tides, j, kind, powers=powers)
                assert not im
                mtx[out + j, m + rank] += modes[i] * modes[k] * re
        return mtx

    electric = matrix("E", 3, 3)
    c = sp.Rational(2**65 * 7**10, 3**18 * 5**11 * 11**7)
    assert (
        sp.factor(
            electric.det() - c * b**4 * (a**2 - 16 * b**2) ** 4 * (a * a + 48 * b * b)
        )
        == 0
    )
    assert electric.subs({a: 1, b: 0}).nullspace() == [sp.eye(7)[:, 3]]
    mixed = matrix("B", 2, 2).col_join(matrix("B", 2, 4))
    assert sp.simplify(mixed * sp.Matrix([b, 0, a, 0, b])) == sp.zeros(14, 1)
    assert mixed.subs({a: 1, b: 0}).rank() == 4
    # Over the other real projective chart b=1, rank 4 iff a principal
    # 4-minor of the Gram matrix is nonzero (sum has no real roots).
    m = mixed.subs(b, 1)
    gram = m.T * m
    discriminant = sum(
        gram.extract(idx, idx).det() for idx in combinations(range(5), 4)
    )
    assert sp.Poly(discriminant, a).count_roots(-sp.oo, sp.oo) == 0

    def row(q, r, t, l):
        def project(ranks, labels, j):
            terms = {}
            for ms in product(*labels):
                y = unnorm_Y(ranks[0], ms[0])
                for rank, mu in zip(ranks[1:], ms[1:], strict=True):
                    y = y.mul(unnorm_Y(rank, mu))
                terms[y.m] = terms.get(y.m, ZERO) + project_u(y, j)[0]
            return terms

        vals = []
        for j in range(0, min(6, 2 * l) + 1, 2):
            qr = project((2, 2, 2), (q, q, q), j)
            rt = project((l, l), (r, t), j)
            v = sum(
                (
                    y
                    * rt.get(-m, ZERO)
                    / sr.rational(
                        Y_norm_sq(j, m).numerator, Y_norm_sq(j, m).denominator
                    )
                    for m, y in qr.items()
                    if abs(m) <= j
                ),
                ZERO,
            )
            vals.append(Fraction(str(_clean(v))))
        return vals

    axis = (0,)
    tri = (-2, 0, 2)
    electric_row = row(axis, axis, axis, 3)
    axis_row = row(axis, axis, axis, 2)
    triaxial_row = row(tri, tri, axis, 2)
    assert electric_row == list(
        map(Fraction, ("2/245", "4/245", "216/29645", "600/77077"))
    )
    e0 = sp.Matrix([axis_row, triaxial_row])
    assert e0.rank() == 2 and e0 * sp.Matrix([-9, -3, 11]) == sp.zeros(2, 1)
    assert row(tri, tri, tri, 2) == [-7007 * c for c in axis_row]
    print(
        f"PASS cubic-free ranks: electric 1/4; mixed values 1/3, gradients 2/3. Mixed rows={axis_row}, {triaxial_row}",
        flush=True,
    )


if __name__ == "__main__":
    main()
