"""Check odd-total-rank quartic Schwarzschild channels in the exact 3D solver.

For L = sum(l), physical inversion gives (-1)**(L + n_B) and time
reversal gives (-1)**n_B. For odd L each call checks the vanishing
sources of both the inversion-forbidden and time-reversal-forbidden legs.
"""

import sys
from pathlib import Path

from sympy.physics.wigner import clebsch_gordan
from symrs import rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ernst_perturb import ZERO
from solver import compute_cubic_obstruction


def main() -> None:
    verify_family("E", 2, 2, ((3, 2), (5, 4)), 2, (4864, 315))
    verify_family("E", 2, 3, ((4, 2),), 3, (2944, 2475))
    verify_family("B", 3, 2, ((3, 2),), 4, (65536, 1926925))


def verify_family(
    repeated_kind: str,
    repeated_l: int,
    single_l: int,
    forbidden: tuple[tuple[int, int], ...],
    control_l: int,
    control_value: tuple[int, int],
) -> None:
    single_kind = "B" if repeated_kind == "E" else "E"
    tides = [(repeated_kind, repeated_l, 1), (single_kind, single_l, 0)]
    control_key = "I_beta" if single_kind == "B" else "I_phi"
    control = compute_cubic_obstruction(tides, (2, 1), control_l)
    value = control[control_key]
    assert value == (rational(*control_value), ZERO), (
        tides,
        control_l,
        control_key,
        value,
    )
    print(f"{tides} -> l={control_l}, m=2: {control_key}={value[0]}")

    for l_out, j in forbidden:
        # Repeated tides couple to J, and the two other legs to the same J.
        # This overlap checks the EEBB leg independently of the GR solver.
        overlap = clebsch_gordan(repeated_l, repeated_l, j, 1, 1, 2) * clebsch_gordan(
            j, single_l, l_out, 2, 0, 2
        )
        assert overlap != 0, (tides, l_out, j)
        result = compute_cubic_obstruction(tides, (2, 1), l_out)
        sources = result["S_phi"], result["S_beta"]
        assert sources == ((ZERO, ZERO), (ZERO, ZERO)), (tides, l_out, sources)
        print(f"{tides} -> l={l_out}, m=2: S_phi=S_beta=0, J={j} overlap={overlap}")


if __name__ == "__main__":
    main()
