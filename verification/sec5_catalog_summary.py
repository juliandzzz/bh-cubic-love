"""Certify and print minimal raw Cartesian bases for the complex/mixed catalog."""

import sys
from fractions import Fraction
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random

from sympy import Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cartesian_stf import (
    channel_profile,
    contract,
    contraction_graphs,
    graph_key,
    permute_graph,
    random_stf,
)
from general_multipole import angular_overlap, complex_channels, spins, wilson_channels
from sec5_catalog_mixed import invariant


def main():
    pairs = tuple(combinations_with_replacement(range(2, 7), 2))
    rng = Random(21346)
    families = {}
    for left, right in product(pairs, repeat=2):
        ranks = (*left, *right)
        if sum(ranks) > 12 or sum(ranks) % 2 or left > right:
            continue
        basis, values, mixed = cartesian_coupling(ranks, rng)
        if basis:
            families.setdefault(tuple(sorted(ranks)), []).append(ranks)
            print(f"{left}|{right}: {basis} -> {tuple(map(str, values))}")
            if sum(ranks) <= 10:
                print(f"Mixed {left}|{right}: {tuple(map(str, mixed))}")
    verify_pure_reconstruction(families, rng)
    verify_mixed_reconstruction(families, rng)
    verify_square_decompositions()
    print("Certified four crossed-square decompositions.")


def cartesian_coupling(ranks, rng):
    """Return preferred contraction graphs and complex/real coefficients."""
    a, b, c, d = ranks
    js = tuple(j for j in spins(ranks) if not (j % 2 and (a == b or c == d)))
    if not js:
        return (), (), ()
    ck = complex_channels(ranks)
    mixed = wilson_channels("EEBB", ranks)
    graph_candidates = paired_graphs(ranks)
    rows, target = [], []
    for _ in range(2 * len(js) + 2):
        w1, wbar3 = random_stf(a, rng), random_stf(c, rng)
        w2 = w1 if a == b else random_stf(b, rng)
        wbar4 = wbar3 if c == d else random_stf(d, rng)
        tides = w1, w2, wbar3, wbar4
        rows.append([contract(g, tides) for g in graph_candidates])
        target.append(
            [evaluate_channels(ranks, coeffs, tides) for coeffs in (ck, mixed)]
        )
    columns = Matrix(rows)
    pivots = columns.rref()[1]
    # The pair irreps supply an upper bound on the invariant-space dimension.
    # Exact rank saturation makes these samples a proof of operator equality.
    assert len(pivots) == len(js), (ranks, pivots, js)
    basis = tuple(graph_candidates[i] for i in pivots)
    values, free = columns[:, list(pivots)].gauss_jordan_solve(Matrix(target))
    assert not free.rows, ranks
    return basis, tuple(values[:, 0]), tuple(values[:, 1])


def verify_pure_reconstruction(families, rng):
    for ranks, pairings in families.items():
        for _ in range(3):
            tides = {l: random_stf(l, rng) for l in sorted(set(ranks))}
            reconstructed = sum(
                (1 if pairing[:2] == pairing[2:] else 2)
                * evaluate_channels(
                    pairing,
                    complex_channels(pairing),
                    tuple(tides[l] for l in pairing),
                )
                for pairing in pairings
            )
            expected = evaluate_channels(
                ranks,
                wilson_channels("EEEE", ranks),
                tuple(tides[l] for l in ranks),
            )
            assert reconstructed == expected, (ranks, reconstructed, expected)


def verify_mixed_reconstruction(families, rng):
    for ranks, pairings in families.items():
        orientations = [p for p in pairings]
        orientations.extend(p[2:] + p[:2] for p in pairings if p[:2] != p[2:])
        species_by_rank = {
            tuple(sorted(zip(kinds, ranks, strict=True)))
            for kinds in magnetic_slot_choices()
        }
        tides = {
            (kind, l): random_stf(l, rng) for kind in "EB" for l in sorted(set(ranks))
        }
        for species in species_by_rank:
            reconstructed = sum(
                (-1 if kinds[2:].count("B") % 2 == 0 else 1)
                * evaluate_channels(
                    p, complex_channels(p), tuple(tides[s] for s in slots)
                )
                for p in orientations
                for kinds in magnetic_slot_choices()
                if tuple(sorted(slots := tuple(zip(kinds, p, strict=True)))) == species
            )
            kinds, order = zip(*species, strict=True)
            expected = evaluate_channels(
                order,
                wilson_channels("".join(kinds), order),
                tuple(tides[s] for s in species),
            )
            assert reconstructed == expected, (species, reconstructed, expected)


def magnetic_slot_choices():
    return ("BBEE", "BEBE", "BEEB", "EBBE", "EBEB", "EEBB")


def evaluate_channels(ranks, coefficients, tides):
    return sum(
        v * channel_profile(ranks, j, tides) / 4 for j, v in coefficients.items() if v
    )


def verify_square_decompositions():
    crossed = ((0, 2), (1, 3))
    exchanged = ((0, 3), (1, 2))
    decompositions = (
        ("EEBB", (2, 2, 2, 2), {1: Fraction(-64, 6075), 3: Fraction(128, 2835)}),
        ("EEBB", (2, 2, 3, 3), {2: Fraction(-128, 654885), 4: Fraction(1472, 2338875)}),
        ("EEEE", (2, 2, 3, 3), {4: Fraction(448, 1002375)}),
        (
            "EEEE",
            (2, 2, 4, 4),
            {3: Fraction(-64, 39092625), 5: Fraction(512, 86003775)},
        ),
    )
    for kinds, ranks, squares in decompositions:
        # Each pair has identical external fields, hence odd same-pair J is absent.
        original = {
            j: v for j, v in wilson_channels(kinds, ranks).items() if v and not j % 2
        }
        for ms in product(*(range(-r, r + 1) for r in ranks)):
            if sum(ms):
                continue
            angles = tuple(zip(ranks, ms, strict=True))
            result = sum(v * angular_overlap(ranks, ms, j) for j, v in original.items())
            expected = sum(
                v
                * (
                    invariant(angles, (j, j), crossed)
                    + invariant(angles, (j, j), exchanged)
                )
                / 2
                for j, v in squares.items()
            )
            assert result == expected, (kinds, ranks, ms, result, expected)


def paired_graphs(ranks):
    swaps = [(0, 1, 2, 3)]
    if ranks[0] == ranks[1]:
        swaps.append((1, 0, 2, 3))
    if ranks[2] == ranks[3]:
        swaps.extend((a, b, d, c) for a, b, c, d in tuple(swaps))
    canonical = {
        min((permute_graph(g, p) for p in swaps), key=graph_key)
        for g in contraction_graphs(ranks)
    }
    return sorted(canonical, key=graph_key)


if __name__ == "__main__":
    main()
