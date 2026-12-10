"""Master reproducible verification suite for all paper claims.

Run with:
  python -B verification/verify_all.py [--fast]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

FAST_SUITE: list[tuple[str, list[str]]] = [
    ("All-orders self-dual Toda proof & 4D Petrov Type D", ["verification/sec3_self_dual_toda.py"]),
    ("Toda affine Hessian MHV kernel (44/44 J & families)", ["verification/sec4_toda_mhv_hessian.py"]),
    ("12PN/14PN binary dynamics, Taylor-Poisson & sign cones", ["verification/sec6_12pn_binary_dynamics.py"]),
    ("All-l axisymmetric spectrum, channel zeros & stretched theorem", ["verification/sec4_channel_rules_spectrum.py"]),
    ("All-rank J=0,1 Kronecker-delta orthogonality proof (SymRS)", ["verification/sec4_low_spin_orthogonality.py"]),
    ("Coaxial electromagnetic Ernst/Toda vanishing & Hessian audit (SymRS)", ["verification/sec4_axisymmetric_ernst.py"]),
    ("Full 4D vacuum Einstein R_{mu nu}=0 for 12PN E2^2 B2^2", ["verification/sec6_4d_einstein_exact.py"]),
    ("Catalog graph bases, complex K_J reconstruction & squares", ["verification/sec5_catalog_summary.py"]),
    ("Odd-total-rank parity selection rule & direct 3D zeros", ["verification/sec5_odd_parity.py"]),
    ("Degree-5 quartic positive & diagnostic controls", ["verification/sec7_quartic_d5_audit.py", "response-controls"]),
    ("Nonperturbative 3D finite-slab Toda PDE solver & paper figures", ["verification/sec5_toda_slab_experiment.py"]),
]

FULL_EXTRA: list[tuple[str, list[str]]] = [
    ("All-multipole d=5 no-running proof, Toda Wronskian & metric matching", ["verification/sec7_d5_no_running_proof.py"]),
    ("Degree-5 aligned triaxial cubic-free polynomial check", ["verification/sec7_quartic_d5_audit.py", "aligned-cubic"]),
    ("Degree-5 all-quadrupolar B_2^4 -> phi_2 check", ["verification/sec7_quartic_d5_audit.py", "magnetic-four"]),
    ("Degree-5 all-quadrupolar E_2^4 -> phi_2 check", ["verification/sec7_quartic_d5_audit.py", "electric-four"]),
    ("Degree-5 mixed reciprocity counterexample (4A-B != 0)", ["verification/sec7_quartic_d5_audit.py", "mixed-reciprocal"]),
    ("Degree-5 electric reciprocity counterexample (10A-B != 0)", ["verification/sec7_quartic_d5_audit.py", "electric-reciprocal"]),
    ("Degree-5 full-rank angular-basis zero-running audit", ["verification/sec7_quartic_d5_audit.py", "angular-basis"]),
    ("82 direct 3D GR mixed STF projections (12PN & 14PN)", ["verification/sec5_catalog_mixed.py"]),
    ("Symbolic infinite families (2,2;l,l) and (2,2;l,l+2)", ["verification/sec5_infinite_families.py"]),
    ("Reference 2612.04246 Wolfram ancillary & Table I checks", ["verification/sec5_reference_ancillary.py"]),
    ("195 direct 3D GR projections across 62 sectors incl. 2345", ["verification/sec5_catalog_general.py"]),
]


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify all paper claims.")
    parser.add_argument("--fast", action="store_true", help="Run fast core suite (~45s)")
    args = parser.parse_args()

    suite = FAST_SUITE if args.fast else FAST_SUITE + FULL_EXTRA
    t_total = time.monotonic()
    failures = 0

    for label, cmd_args in suite:
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, "-B", *cmd_args],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        dt = time.monotonic() - t0
        status = "PASS" if proc.returncode == 0 else "FAIL"
        cmd_str = " ".join(cmd_args)
        print(f"[{status}] {dt:6.2f}s  {label} ({cmd_str})", flush=True)
        if proc.returncode != 0:
            failures += 1
            print(proc.stdout[-1500:], file=sys.stderr)
            print(proc.stderr[-1500:], file=sys.stderr)

    dt_total = time.monotonic() - t_total
    passed = len(suite) - failures
    print(f"\nSummary: {passed}/{len(suite)} passed in {dt_total:.2f}s.")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
