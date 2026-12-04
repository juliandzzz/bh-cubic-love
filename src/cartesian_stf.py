"""Exact Cartesian symmetric-trace-free tensor algebra for cubic-tide matching.

This module is independent of the Mathematica ancillaries: STF tensors are exact
rational component dictionaries, contractions are explicit index sums, and the
spin-J channel product of four tidal moments is evaluated from the harmonic
decomposition of Cartesian polynomials on the sphere (Laplacian projection and
monomial sphere integrals).  No 3j/6j symbols enter here.

Conventions (paper 2612.04246, App. B):
  * a rank-l STF moment E_{i1...il} defines the angular profile
        f(n) = E_{i1...il} n^{i1}...n^{il} / l! ,
  * the channel product is Pi_J(12|34) of Eq. (Pi) with V_ij = f_i f_j in the
    polar case and V_ij = eps^{AB} D_A f_i D_B f_j = n.(grad f_i x grad f_j)
    in the axial case,
  * Pi_J = pi * (rational function of E), and `channel_profiles` returns the
    rational part, i.e. Pi_J / pi.

Contraction graphs follow operators.wl: n = (n12,n13,n14,n23,n24,n34) with
sum_j n_ij = l_i; the value of the graph on four moments is the full scalar
contraction, symmetrized over permutations of equal-rank legs.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial
from random import Random

import sympy as sp

Index = tuple[int, ...]
STF = dict[Index, Fraction]
Monomial = tuple[int, int, int]
Polynomial = dict[Monomial, Fraction]

PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


# Polynomials in three Cartesian variables


def poly_add(p: Polynomial, q: Polynomial) -> Polynomial:
    out = dict(p)
    for monomial, coefficient in q.items():
        value = out.get(monomial, Fraction(0)) + coefficient
        if value:
            out[monomial] = value
        elif monomial in out:
            del out[monomial]
    return out


def poly_scale(p: Polynomial, factor: Fraction) -> Polynomial:
    if not factor:
        return {}
    return {monomial: coefficient * factor for monomial, coefficient in p.items()}


def poly_mul(p: Polynomial, q: Polynomial) -> Polynomial:
    out: Polynomial = {}
    for (a1, b1, c1), x in p.items():
        for (a2, b2, c2), y in q.items():
            monomial = (a1 + a2, b1 + b2, c1 + c2)
            value = out.get(monomial, Fraction(0)) + x * y
            if value:
                out[monomial] = value
            elif monomial in out:
                del out[monomial]
    return out


def poly_derivative(p: Polynomial, axis: int) -> Polynomial:
    out: Polynomial = {}
    for monomial, coefficient in p.items():
        power = monomial[axis]
        if not power:
            continue
        lower = list(monomial)
        lower[axis] -= 1
        out[tuple(lower)] = coefficient * power
    return out


def poly_laplacian(p: Polynomial) -> Polynomial:
    out: Polynomial = {}
    for axis in range(3):
        out = poly_add(out, poly_derivative(poly_derivative(p, axis), axis))
    return out


def poly_r2() -> Polynomial:
    return {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}


def poly_degree(p: Polynomial) -> int:
    return max((sum(monomial) for monomial in p), default=-1)


def poly_from_tensor(tensor: STF, rank: int) -> Polynomial:
    """Return E_{i1...il} n^{i1}...n^{il} as a polynomial."""
    out: Polynomial = {}
    for indices, coefficient in tensor.items():
        if not coefficient:
            continue
        counts = [indices.count(axis) for axis in range(3)]
        multinomial = factorial(rank)
        for count in counts:
            multinomial //= factorial(count)
        monomial = (counts[0], counts[1], counts[2])
        value = out.get(monomial, Fraction(0)) + coefficient * multinomial
        if value:
            out[monomial] = value
        elif monomial in out:
            del out[monomial]
    return out


def poly_axial(f: Polynomial, g: Polynomial) -> Polynomial:
    """n . (grad f x grad g), the axial product of Eq. (V)."""
    fx, fy, fz = (poly_derivative(f, axis) for axis in range(3))
    gx, gy, gz = (poly_derivative(g, axis) for axis in range(3))
    cx = poly_add(poly_mul(fy, gz), poly_scale(poly_mul(fz, gy), Fraction(-1)))
    cy = poly_add(poly_mul(fz, gx), poly_scale(poly_mul(fx, gz), Fraction(-1)))
    cz = poly_add(poly_mul(fx, gy), poly_scale(poly_mul(fy, gx), Fraction(-1)))
    result = poly_add(
        poly_mul({(1, 0, 0): Fraction(1)}, cx), poly_mul({(0, 1, 0): Fraction(1)}, cy)
    )
    return poly_add(result, poly_mul({(0, 0, 1): Fraction(1)}, cz))


def harmonic_decomposition(p: Polynomial) -> dict[int, Polynomial]:
    """Decompose a homogeneous polynomial as sum_s r^{2s} H_{d-2s}, with H_j harmonic.

    Uses the exact trace-subtraction projector for the top harmonic of degree d,
    H_d = sum_s c_s r^{2s} Delta^s P with c_s from the recurrence
    c_{s+1} = -c_s / [2(s+1)(2d-2s-1)], and the companion identity
    P - H_d = r^2 R,  R = -sum_{s>=1} c_s r^{2(s-1)} Delta^s P.
    """
    components: dict[int, Polynomial] = {}
    current = p
    while current:
        degree = poly_degree(current)
        if degree == 0:
            components[0] = current
            break
        top, remainder = _harmonic_split(current, degree)
        components[degree] = top
        current = remainder
    return components


def _harmonic_split(p: Polynomial, degree: int) -> tuple[Polynomial, Polynomial]:
    top = p
    remainder: Polynomial = {}
    term = p
    denominator = 1
    for order in range(1, degree // 2 + 1):
        term = poly_laplacian(term)
        denominator *= -2 * order * (2 * degree - 2 * order + 1)
        top = poly_add(
            top,
            poly_scale(poly_mul(poly_r2_power(order), term), Fraction(1, denominator)),
        )
        remainder = poly_add(
            remainder,
            poly_scale(
                poly_mul(poly_r2_power(order - 1), term), Fraction(-1, denominator)
            ),
        )
    return top, remainder


def poly_r2_power(power: int) -> Polynomial:
    result: Polynomial = {(0, 0, 0): Fraction(1)}
    for _ in range(power):
        result = poly_mul(result, poly_r2())
    return result


def double_factorial(n: int) -> int:
    if n <= 0:
        return 1
    result = 1
    while n > 0:
        result *= n
        n -= 2
    return result


def sphere_integral_over_pi(p: Polynomial) -> Fraction:
    """Return int_{S^2} p dOmega / pi for a polynomial p."""
    total = Fraction(0)
    for (a, b, c), coefficient in p.items():
        if (a & 1) or (b & 1) or (c & 1):
            continue
        ratio = Fraction(
            4
            * double_factorial(a - 1)
            * double_factorial(b - 1)
            * double_factorial(c - 1),
            double_factorial(a + b + c + 1),
        )
        total += coefficient * ratio
    return total


# Exact symmetric trace-free tensors


@cache
def stf_basis(rank: int) -> tuple[STF, ...]:
    """A rational basis of rank-`rank` symmetric trace-free tensors (dim 2l+1)."""
    keys = list(combinations_with_replacement(range(3), rank))
    position = {key: i for i, key in enumerate(keys)}
    rows: list[list[int]] = []
    for first, second in combinations(range(rank), 2):
        others = [slot for slot in range(rank) if slot not in (first, second)]
        for values in product(range(3), repeat=rank - 2):
            row = [0] * len(keys)
            for repeated in range(3):
                indices = [0] * rank
                indices[first] = indices[second] = repeated
                for slot, value in zip(others, values, strict=True):
                    indices[slot] = value
                row[position[tuple(sorted(indices))]] += 1
            rows.append(row)
    basis: list[STF] = []
    for vector in sp.Matrix(rows).nullspace():
        basis.append(
            {
                keys[i]: Fraction(int(vector[i].p), int(vector[i].q))
                for i in range(len(keys))
                if vector[i]
            }
        )
    assert len(basis) == 2 * rank + 1, (rank, len(basis))
    return tuple(basis)


def random_stf(rank: int, rng: Random, spread: int = 3) -> STF:
    """A random rational STF tensor (generic with probability one).

    Generates a random homogeneous polynomial of degree `rank`, projects it onto
    the harmonic subspace with the exact trace-subtraction projector, and reads
    off the symmetric-trace-free components.  This avoids solving the rank-l
    trace constraints and stays fast at high rank.
    """
    monomials = [
        (a, b, rank - a - b) for a in range(rank + 1) for b in range(rank - a + 1)
    ]
    top: Polynomial = {}
    for _ in range(100):
        polynomial = {
            monomial: Fraction(rng.randint(-spread, spread)) for monomial in monomials
        }
        polynomial = {
            monomial: value for monomial, value in polynomial.items() if value
        }
        if not polynomial:
            continue
        top = _harmonic_split(polynomial, rank)[0]
        if top:
            break
    else:
        raise RuntimeError(
            f"failed to draw a nonzero harmonic polynomial of degree {rank}"
        )
    tensor: STF = {}
    for (a, b, c), coefficient in top.items():
        value = coefficient * Fraction(
            factorial(a) * factorial(b) * factorial(c), factorial(rank)
        )
        if value:
            tensor[(0,) * a + (1,) * b + (2,) * c] = value
    assert poly_from_tensor(tensor, rank) == top
    return tensor


def random_sample(ranks: tuple[int, int, int, int], rng: Random) -> tuple[STF, ...]:
    return tuple(random_stf(rank, rng) for rank in ranks)


# Channel products from Cartesian polynomials


def channels(ranks: tuple[int, int, int, int]) -> range:
    low = max(abs(ranks[0] - ranks[1]), abs(ranks[2] - ranks[3]))
    high = min(ranks[0] + ranks[1], ranks[2] + ranks[3])
    return range(low, high + 1)


@cache
def sym_perms(
    ranks: tuple[int, int, int, int],
) -> tuple[tuple[int, int, int, int], ...]:
    return tuple(
        p for p in permutations(range(4)) if tuple(ranks[i] for i in p) == ranks
    )


def channel_profiles(
    ranks: tuple[int, int, int, int], spin: int, tensors: tuple[STF, STF, STF, STF]
) -> Fraction:
    """Pi_J(12|34)/pi for profiles E_i n^{l_i}/l_i!, symmetrized over equal legs."""
    if spin not in channels(ranks):
        return Fraction(0)
    total = Fraction(0)
    for permutation in sym_perms(ranks):
        ordered = [tensors[permutation[i]] for i in range(4)]
        total += channel_profile(ranks, spin, ordered)
    return total


def channel_profile(
    ranks: tuple[int, int, int, int], spin: int, tensors: list[STF]
) -> Fraction:
    """Pi_J(12|34)/pi for one labelled ordering of four profiles E_i n^{l_i}/l_i!.

    No equal-leg symmetrization: the caller chooses the slot ordering.
    """
    profiles: list[Polynomial] = []
    for rank, tensor in zip(ranks, tensors, strict=True):
        profiles.append(
            poly_scale(poly_from_tensor(tensor, rank), Fraction(1, factorial(rank)))
        )
    axial = (ranks[0] + ranks[1] + spin) % 2 == 1
    if axial:
        first = poly_axial(profiles[0], profiles[1])
        second = poly_axial(profiles[2], profiles[3])
    else:
        first = poly_mul(profiles[0], profiles[1])
        second = poly_mul(profiles[2], profiles[3])
    first_parts = harmonic_decomposition(first)
    second_parts = harmonic_decomposition(second)
    if spin not in first_parts or spin not in second_parts:
        return Fraction(0)
    return sphere_integral_over_pi(poly_mul(first_parts[spin], second_parts[spin]))


# Contraction graphs (operators.wl conventions)


def contraction_graphs(ranks: tuple[int, int, int, int]) -> list[tuple[int, ...]]:
    """All n = (n12,n13,n14,n23,n24,n34) with sum_j n_ij = l_i."""
    l1, l2, l3, l4 = ranks
    graphs: list[tuple[int, ...]] = []
    for n12 in range(min(l1, l2) + 1):
        for n13 in range(min(l1 - n12, l3) + 1):
            n14 = l1 - n12 - n13
            for n23 in range(min(l2 - n12, l3 - n13) + 1):
                n24 = l2 - n12 - n23
                n34 = l3 - n13 - n23
                if n14 >= 0 and n24 >= 0 and n34 >= 0 and n14 + n24 + n34 == l4:
                    graphs.append((n12, n13, n14, n23, n24, n34))
    return graphs


def permute_graph(
    graph: tuple[int, ...], permutation: tuple[int, ...]
) -> tuple[int, ...]:
    matrix = [[0] * 4 for _ in range(4)]
    for (first, second), value in zip(PAIRS, graph, strict=True):
        matrix[first][second] = matrix[second][first] = value
    return tuple(
        matrix[permutation[first]][permutation[second]] for first, second in PAIRS
    )


def graph_key(graph: tuple[int, ...]) -> tuple[int, int, int, int, int]:
    """operators.wl preference order: most indices inside (12) and (34) first."""
    return (
        -(graph[0] + graph[5]),
        -sum(value == 0 for value in graph),
        -graph[0],
        -graph[1],
        -graph[2],
    )


def canonical_graph(
    ranks: tuple[int, int, int, int], graph: tuple[int, ...]
) -> tuple[int, ...]:
    return min((permute_graph(graph, p) for p in sym_perms(ranks)), key=graph_key)


def ordered_graphs(ranks: tuple[int, int, int, int]) -> list[tuple[int, ...]]:
    return sorted(
        {canonical_graph(ranks, g) for g in contraction_graphs(ranks)}, key=graph_key
    )


def independent_graph_basis(
    ranks: tuple[int, int, int, int], sample_count: int = 0, seed: int = 0
) -> tuple[tuple[int, ...], ...]:
    """Minimal raw Cartesian contraction basis for four STF slots of given ranks.

    This is the mixed-species basis generator: assign E/B labels to the four
    slots externally; the independent full contractions are the same.  Pivots
    are chosen by exact row reduction of generic rational STF samples.
    """
    graphs = ordered_graphs(ranks)
    count = sample_count or len(graphs) + 4
    rng = Random(seed + 1000 * sum(ranks))
    samples = [random_sample(ranks, rng) for _ in range(count)]
    matrix = sp.Matrix(
        [
            [contract_symmetrized(ranks, graph, sample) for graph in graphs]
            for sample in samples
        ]
    )
    return tuple(graphs[i] for i in matrix.rref()[1])


def graph_labels(graph: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    legs: list[list[int]] = [[], [], [], []]
    label = 0
    for (first, second), count in zip(PAIRS, graph, strict=True):
        for _ in range(count):
            label += 1
            legs[first].append(label)
            legs[second].append(label)
    return tuple(tuple(sorted(leg)) for leg in legs)


def contract(graph: tuple[int, ...], tensors: tuple[STF, ...]) -> Fraction:
    """Full scalar contraction of four STF tensors along `graph`."""
    labels = graph_labels(graph)
    label_count = max((max(leg) if leg else 0 for leg in labels), default=0)
    total = Fraction(0)
    for values in product(range(3), repeat=label_count):
        term = Fraction(1)
        for leg, tensor in zip(labels, tensors, strict=True):
            component = tuple(sorted(values[label - 1] for label in leg))
            value = tensor.get(component)
            if value is None:
                term = Fraction(0)
                break
            term *= value
        total += term
    return total


def contract_symmetrized(
    ranks: tuple[int, int, int, int], graph: tuple[int, ...], tensors: tuple[STF, ...]
) -> Fraction:
    return sum(
        (
            contract(graph, tuple(tensors[p[i]] for i in range(4)))
            for p in sym_perms(ranks)
        ),
        Fraction(0),
    )


# Exact reference operator expansion


@dataclass(frozen=True)
class ChannelOperator:
    """Expansion of Pi_J(12|34) on the ordered contraction basis.

    `coefficients` are rational: the operator value is pi * sum_g c_g O_g.
    `pivots` are the indices of the independent graphs selected by exact row
    reduction, i.e. operators.wl basisData["pivots"] semantics.
    """

    ranks: tuple[int, int, int, int]
    spin: int
    graphs: tuple[tuple[int, ...], ...]
    pivots: tuple[int, ...]
    coefficients: tuple[Fraction, ...]

    @property
    def basis(self) -> tuple[tuple[int, ...], ...]:
        return tuple(self.graphs[i] for i in self.pivots)

    @property
    def basis_coefficients(self) -> tuple[Fraction, ...]:
        return tuple(self.coefficients[i] for i in self.pivots)

    def value(self, tensors: tuple[STF, ...]) -> Fraction:
        """Evaluate the operator as pi * sum c_g O_g, in units of pi."""
        return sum(
            (
                c * contract_symmetrized(self.ranks, g, tensors)
                for c, g in zip(self.coefficients, self.graphs, strict=True)
            ),
            Fraction(0),
        )


def channel_operator(
    ranks: tuple[int, int, int, int], spin: int, sample_count: int = 0, seed: int = 0
) -> ChannelOperator:
    """Determine the exact contraction expansion of Pi_J(12|34)."""
    if spin not in channels(ranks):
        raise ValueError(f"spin {spin} not in channels {tuple(channels(ranks))}")
    graphs = ordered_graphs(ranks)
    count = sample_count or len(graphs) + 6
    rng = Random(seed + 1000 * sum(ranks) + spin)
    samples = [random_sample(ranks, rng) for _ in range(count)]
    matrix = sp.Matrix(
        [[contract_symmetrized(ranks, g, sample) for g in graphs] for sample in samples]
    )
    values = sp.Matrix([channel_profiles(ranks, spin, sample) for sample in samples])
    pivots = tuple(matrix.rref()[1])
    independent = matrix[:, list(pivots)]
    solution, free = independent.gauss_jordan_solve(values)
    assert not free, (ranks, spin, "non-unique channel expansion")
    coefficients = tuple(
        Fraction(int(solution[i].p), int(solution[i].q)) for i in range(len(pivots))
    )
    residual = independent * solution - values
    assert all(entry == 0 for entry in residual), (ranks, spin, "failed sample fit")
    full = [Fraction(0)] * len(graphs)
    for pivot, coefficient in zip(pivots, coefficients, strict=True):
        full[pivot] = coefficient
    return ChannelOperator(ranks, spin, tuple(graphs), pivots, tuple(full))


def channel_operator_verify(
    operator: ChannelOperator, sample_count: int = 6, seed: int = 999
) -> None:
    """Check an operator expansion against the independent polynomial channel product."""
    rng = Random(seed + 1000 * sum(operator.ranks) + operator.spin)
    for _ in range(sample_count):
        sample = random_sample(operator.ranks, rng)
        expected = channel_profiles(operator.ranks, operator.spin, sample)
        actual = operator.value(sample)
        assert actual == expected, (
            operator.ranks,
            operator.spin,
            sample,
            actual,
            expected,
        )


def operator_table(ranks: tuple[int, int, int, int]) -> dict[int, ChannelOperator]:
    return {spin: channel_operator(ranks, spin) for spin in channels(ranks)}
