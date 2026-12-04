"""Match every leading parity-even EEBB contact through 15PN to the GR solver.

Run with: python -B verification/sec5_catalog_mixed.py. The report contains exact
Cartesian STF coefficients and the direct projection rows that determine them.
"""

from __future__ import annotations

import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from multiprocessing import get_context
from pathlib import Path

import sympy as sp
from sympy.polys.rings import PolyElement, ring

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from general_multipole import obstruction

Tide = tuple[str, int]
Mode = tuple[str, int, int]
Slots = tuple[Tide, Tide, Tide, Tide]
RING, X, Y, Z = ring("x y z", sp.QQ_I)
XYZ = (X, Y, Z)
R2 = X**2 + Y**2 + Z**2
IM = sp.QQ_I.from_sympy(sp.I)
EPSILON = ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
           (1, 0, 2, -1), (2, 1, 0, -1), (0, 2, 1, -1))
PAIRS = ((0, 1), (2, 3))


@dataclass(frozen=True)
class Projection:
    inputs: tuple[Mode, ...]
    powers: tuple[int, ...]
    output: Tide
    row: tuple[Fraction, ...]

    @property
    def m(self) -> int:
        return sum(n * tide[2] for n, tide in zip(self.powers, self.inputs, strict=True))


def main() -> None:
    catalog = list(enumerate_catalog())
    assert Counter({pn: sum(len(js) for p, _, js in catalog if p == pn)
                    for pn in (12, 14)}) == {12: 3, 14: 15}
    plans = [(pn, slots, js, [select_projections(slots, js, out)
                            for out in dict.fromkeys(slots)])
             for pn, slots, js in catalog]
    tasks = [p for _, _, _, legs in plans for leg in legs for p in leg]
    assert len({(p.inputs, p.powers, p.output) for p in tasks}) == len(tasks)
    with ProcessPoolExecutor(max_workers=8, mp_context=get_context("spawn")) as pool:
        values = iter(pool.map(direct_projection, tasks))
        for pn, slots, js, legs in plans:
            name = " ".join(f"{kind}{l}" for kind, l in slots)
            print(f"\n**{pn}PN: {name}** (J={js})\n")
            print("| Output | Input modes and powers | $m_{out}$ | $I$ | STF row |")
            print("|---|---|---:|---:|---|")
            fits = [verify_leg(leg, [next(values) for _ in leg]) for leg in legs]
            assert all(fit == fits[0] for fit in fits), (name, fits)
            print("\nCoefficients: " + ", ".join(map(str, fits[0])) + ".", flush=True)
    print(f"\nVerified {len(tasks)} direct projection rows.")
    verify_12pn_repairing()


def enumerate_catalog():
    rank_pairs = [(a, b) for a, b in combinations_with_replacement(range(2, 6), 2)
                  if a + b <= 7]
    for (a, b), (c, d) in product(rank_pairs, repeat=2):
        degree_sum = a + b + c + d
        if degree_sum > 11 or degree_sum % 2:
            continue
        js = tuple(sorted(set(spins(a, b)) & set(spins(c, d))))
        if js:
            yield degree_sum + 4, (("E", a), ("E", b), ("B", c), ("B", d)), js


def spins(a: int, b: int) -> range:
    return range(abs(a - b), a + b + 1, 2 if a == b else 1)


def select_projections(slots: Slots, js: tuple[int, ...], output: Tide) -> list[Projection]:
    input_types = list(slots)
    input_types.remove(output)
    input_types.sort()
    candidates = []
    for ms in product(*(range(-l, l + 1) for _, l in input_types)):
        m = sum(ms)
        modes = tuple((kind, l, mu) for (kind, l), mu in zip(input_types, ms, strict=True))
        if not (0 <= m <= output[1] and modes == tuple(sorted(modes))):
            continue
        counts = Counter(modes)
        p = Projection(tuple(counts), tuple(counts.values()), output,
                       stf_row(slots, js, output, modes, m))
        if any(p.row):
            candidates.append(p)
    candidates.sort(key=lambda p: (len(p.inputs), sum(abs(q[2]) for q in p.inputs),
                                   p.inputs))
    pivot, checks = [], []
    for p in candidates:
        if p.row not in [q.row for q in pivot + checks]:
            if len(pivot) < len(js) and sp.Matrix([q.row for q in [*pivot, p]]).rank() > len(pivot):
                pivot.append(p)
            else:
                checks.append(p)
    # Keep one low-cost check and one fully polarized check (three independent amplitudes).
    extra = max(checks[1:], key=lambda p: (len(p.inputs), p.m, p.inputs))
    assert len(pivot) == len(js) and len(extra.inputs) == 3, (slots, output)
    return [*pivot, checks[0], extra]


def stf_row(slots: Slots, js: tuple[int, ...], output: Tide,
            inputs: tuple[Mode, ...], m: int) -> tuple[Fraction, ...]:
    full_modes = sorted((*inputs, (*output, -m)))
    interleavings = prod(factorial(n) for n in Counter(slots).values()) // prod(
        factorial(n) for n in Counter(inputs).values())
    norm = y_norm_sq(output[1], m)
    angles = tuple((l, mu) for _, l, mu in full_modes)
    return tuple(2 * norm * interleavings * invariant(angles, (j, j), PAIRS) for j in js)


def y_norm_sq(l: int, m: int) -> Fraction:
    return Fraction((2 * l + 1) * factorial(l - abs(m)), factorial(l + abs(m)))


@cache
def invariant(angles, spins, pairs) -> Fraction:
    a, b = [couple(*angles[i], *angles[k], j) for (i, k), j in zip(pairs, spins, strict=True)]
    result = inner(a, b, spins[0])
    assert not result.y, (angles, spins, pairs, result)
    return Fraction(int(result.x.numerator), int(result.x.denominator))


@cache
def couple(a: int, ma: int, b: int, mb: int, j: int) -> PolyElement:
    if abs(ma + mb) > j:
        return RING.zero
    odd = (a + b - j) % 2
    k = (a + b - j) // 2
    A, B = tide_tensor(a, ma), tide_tensor(b, mb)
    numerator = RING.zero
    for counts in compositions(k):
        va, vb = partial(A, counts), partial(B, counts)
        if odd:
            term = sum((sign * XYZ[z] * va.diff(XYZ[i]) * vb.diff(XYZ[h])
                        for i, h, z, sign in EPSILON), RING.zero)
        else:
            term = va * vb
        numerator += multinomial(k, counts) * term
    denominator = factorial(a) * factorial(b) // (factorial(a - k - odd) * factorial(b - k - odd))
    result = harmonic_part(numerator.quo_ground(denominator), j)
    assert not laplacian(result), (a, ma, b, mb, j, result)
    return result


@cache
def tide_tensor(l: int, m: int) -> PolyElement:
    u = sp.Symbol("u")
    coeffs = sp.Poly(sp.diff(sp.legendre(l, u), u, abs(m)), u).terms()
    reduced = sum((sp.QQ_I.from_sympy(c) * Z**p * R2**((l - abs(m) - p) // 2)
                   for (p,), c in coeffs), RING.zero)
    poly = factorial(l) * reduced * (X + (IM if m >= 0 else -IM) * Y)**abs(m)
    assert not laplacian(poly), (l, m)
    return poly


def compositions(n: int):
    for a in range(n + 1):
        for b in range(n - a + 1):
            yield a, b, n - a - b


def multinomial(n: int, counts: tuple[int, ...]) -> int:
    return factorial(n) // prod(map(factorial, counts))


def partial(p: PolyElement, counts: tuple[int, ...]) -> PolyElement:
    for x, n in zip(XYZ, counts, strict=True):
        for _ in range(n):
            p = p.diff(x)
    return p


def laplacian(p: PolyElement) -> PolyElement:
    return sum((p.diff(x).diff(x) for x in XYZ), RING.zero)


def harmonic_part(p: PolyElement, j: int) -> PolyElement:
    result, term = p, p
    denominator = 1
    for s in range(1, j // 2 + 1):
        term = laplacian(term)
        denominator *= -2 * s * (2 * j - 2 * s + 1)
        result += (R2**s * term).quo_ground(denominator)
    return result


def inner(p: PolyElement, q: PolyElement, j: int):
    return sum((c * q[t] / multinomial(j, t) for t, c in p.items() if t in q), sp.QQ_I.zero)


def direct_projection(p: Projection) -> Fraction:
    from solver import compute_cubic_obstruction

    kind, l = p.output
    source = compute_cubic_obstruction(list(p.inputs), p.powers, l)
    allowed, forbidden = ("I_phi", "I_beta") if kind == "E" else ("I_beta", "I_phi")
    assert tuple(map(str, source[forbidden])) == ("0", "0"), (p, source[forbidden])
    assert str(source[allowed][1]) == "0", (p, source[allowed])
    value = Fraction(str(source[allowed][0]))
    assert obstruction(p.inputs, l, kind, powers=p.powers) == (value, 0), (p, value)
    return value


def verify_leg(projections: list[Projection], values: list[Fraction]) -> tuple[sp.Rational, ...]:
    n = len(projections[0].row)
    system = sp.Matrix([p.row for p in projections])
    v = sp.Matrix(values)
    fit = system[:n, :].inv() * v[:n, :]
    for p, value in zip(projections, values, strict=True):
        kind, l = p.output
        modes = ", ".join(f"{k}{r}[{m}]" + (f"^{power}" if power > 1 else "")
                          for (k, r, m), power in zip(p.inputs, p.powers, strict=True))
        row = ", ".join(map(str, p.row))
        print(f"| {kind}{l} | {modes} | {p.m} | {value} | {row} |")
    assert system * fit == v, (projections, values, fit)
    return tuple(fit)


def verify_12pn_repairing() -> None:
    same = ((0, 1), (2, 3))
    cross = ((0, 2), (1, 3))
    swapped = ((0, 3), (1, 2))
    modes = [tuple((2, m) for m in ms)
             for ms in product(range(-2, 3), repeat=4) if not sum(ms)]
    cart = sp.Matrix([[invariant(a, (j, j), same) for j in (0, 2, 4)] for a in modes])
    columns = sp.Matrix([[invariant(a, (0, 0), same),
                         (invariant(a, (0, 0), cross) + invariant(a, (0, 0), swapped)) / 2,
                         (invariant(a, (1, 1), cross) + invariant(a, (1, 1), swapped)) / 2,
                         (invariant(a, (3, 3), cross) + invariant(a, (3, 3), swapped)) / 2]
                        for a in modes])
    transform, free = cart.gauss_jordan_solve(columns)
    assert not free.rows and cart * transform == columns
    print("\n12PN re-pairing (rows 0,2,4; columns O1,O2,V^2,M^2):", transform)


if __name__ == "__main__":
    main()
