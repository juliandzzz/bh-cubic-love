"""Compare rational channel formulas with independent exact 3D GR projections."""

import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, combinations_with_replacement, permutations, product
from multiprocessing import get_context
from pathlib import Path

from sympy import Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from general_multipole import (
    PAIRINGS,
    angular_overlap,
    channels,
    crossing,
    obstruction,
    radial_exchange,
    spins,
)

FAMILIES = (
    *(
        ranks
        for ranks in combinations_with_replacement(range(2, 7), 4)
        if sum(ranks) <= 12
    ),
    (2, 3, 4, 5),
)


def main():
    verify_wards_and_crossing(FAMILIES)
    assert radial_exchange("EEEE", (2, 2, 2, 2), 0) != radial_exchange(
        "BBBB", (2, 2, 2, 2), 0
    )
    print(
        "Exact Ward and crossing checks passed; uncrossed equality is false.",
        flush=True,
    )
    plans = [
        (ranks, slots, select_projections(slots))
        for ranks in FAMILIES
        for slots in species_plans(ranks)
    ]
    tasks = [p for _, _, group in plans for p in group]
    with ProcessPoolExecutor(max_workers=6, mp_context=get_context("spawn")) as pool:
        results = iter(pool.map(verify_direct, tasks))
        for ranks, slots, group in plans:
            for _ in group:
                next(results)
            name = " ".join(f"{kind}{l}" for kind, l in slots)
            print(f"{ranks}, {name}: {len(group)} exact GR projections", flush=True)
    print(
        f"Verified {len(tasks)} direct projections in {len(plans)} species/rank sectors."
    )


def verify_wards_and_crossing(families):
    patterns = ("EEEE", "BBBB", "BBEE", "EEBB", "BEBE", "EBEB", "BEEB", "EBBE")
    for ranks in families:
        for order in set(permutations(ranks)):
            e, b, x, xc, y, yc, z, zc = (channels(k, order) for k in patterns)
            assert e == b and x == xc and y == yc and z == zc, order
            assert all(e[j] == x[j] + y[j] + z[j] for j in e), order
        if sum(ranks) % 2:
            continue
        for pairing, perm in enumerate(PAIRINGS[1:], 1):
            crossed = tuple(ranks[i] for i in perm)
            for jprime in spins(crossed):
                coeffs = {j: crossing(ranks, jprime, j, pairing) for j in spins(ranks)}
                for ms in ((0, 0, 0, 0), (1, -1, 0, 0), (1, 0, -2, 1)):
                    actual = angular_overlap(
                        crossed, tuple(ms[i] for i in perm), jprime
                    )
                    predicted = sum(
                        v * angular_overlap(ranks, ms, j)
                        for j, v in coeffs.items()
                        if v
                    )
                    assert actual == predicted, (
                        ranks,
                        pairing,
                        jprime,
                        ms,
                        actual,
                        predicted,
                    )


def species_plans(ranks):
    yield tuple(("E", l) for l in ranks)
    yield tuple(("B", l) for l in ranks)
    seen = set()
    for bs in combinations(range(4), 2):
        es, bb = (
            tuple(l for i, l in enumerate(ranks) if (i in bs) == magnetic)
            for magnetic in (False, True)
        )
        slots = tuple(("E", l) for l in es) + tuple(("B", l) for l in bb)
        if slots not in seen:
            seen.add(slots)
            yield slots


def select_projections(slots):
    """Select enough direct harmonic rows to span the symmetric invariant space."""
    output = slots[-1]
    inputs, counts = slots[:-1], Counter(slots)
    ranks = tuple(l for _, l in slots)
    same_slots = [tuple(i for i, s in enumerate(slots) if s == key) for key in counts]
    dimension = invariant_dimension(counts)
    ms_candidates = [
        ms
        for ms in product(*(range(-l, l + 1) for _, l in inputs))
        if 0 <= sum(ms) <= output[1]
        and all(inputs[i] != inputs[i + 1] or ms[i] <= ms[i + 1] for i in (0, 1))
    ]
    ms_candidates.sort(
        key=lambda ms: (len(set(zip(inputs, ms))), sum(map(abs, ms)), ms)
    )
    if sum(ranks) % 2:
        return [probe(inputs, output, next(ms for ms in ms_candidates if sum(ms)))]
    matrix, tests = [], []
    for ms in ms_candidates:
        if len(matrix) == dimension:
            break
        modes = (*ms, -sum(ms))
        column = []
        permutations_within_types = product(
            *(set(permutations(modes[i] for i in indices)) for indices in same_slots)
        )
        for perm in permutations_within_types:
            row = list(modes)
            for indices, values in zip(same_slots, perm, strict=True):
                for i, value in zip(indices, values, strict=True):
                    row[i] = value
            column.append(
                tuple(angular_overlap(ranks, tuple(row), j) for j in spins(ranks))
            )
        row = tuple(sum(coordinates) for coordinates in zip(*column, strict=True))
        if Matrix([*matrix, row]).rank() > len(matrix):
            matrix.append(row)
            tests.append(probe(inputs, output, ms))
    assert len(matrix) == dimension, (slots, dimension, len(matrix))
    # The extra row uses fully polarized input when available.
    return tests + [
        next(
            p
            for ms in ms_candidates[::-1]
            if (p := probe(inputs, output, ms)) not in tests
        )
    ]


def invariant_dimension(counts):
    """Weight-zero minus weight-one multiplicities after identical-slot symmetrization."""
    combined = Counter({0: 1})
    for (_, l), n in counts.items():
        weights = Counter(map(sum, combinations_with_replacement(range(-l, l + 1), n)))
        updated = Counter()
        for m, n_modes in combined.items():
            for w, w_modes in weights.items():
                updated[m + w] += n_modes * w_modes
        combined = updated
    return combined[0] - combined[1]


def probe(inputs, output, ms):
    modes = Counter((k, l, m) for (k, l), m in zip(inputs, ms, strict=True))
    return tuple(modes), tuple(modes.values()), output


def verify_direct(test):
    from fractions import Fraction

    from solver import compute_cubic_obstruction

    modes, powers, (kind, l_out) = test
    result = compute_cubic_obstruction(list(modes), powers, l_out)
    expected = tuple(
        Fraction(str(x)) for x in result["I_phi" if kind == "E" else "I_beta"]
    )
    r = obstruction(modes, l_out, kind, powers=powers)
    assert r == expected, (test, r, expected)
    assert all(x == 0 for x in result["I_beta" if kind == "E" else "I_phi"]), test


if __name__ == "__main__":
    main()
