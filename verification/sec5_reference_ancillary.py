"""Exact Cartesian STF / Parra-Martinez-Podo reference verification.

Reference: J. Parra-Martinez and A. Podo, arXiv:2612.04246, ancillary
`coefficients.wl` (channel couplings, Eq. (29)) and `operators.wl` (channel
operators as Cartesian contractions).

Run with:
    python -B verification/sec5_reference_ancillary.py [--ancillary PATH]
    python -B verification/sec5_reference_ancillary.py --full [--ancillary PATH]

What is verified
----------------
1. `coefficients.wl` is an algorithm, not a stored table.  The right-hand sides
   of `sn`, `Ic`, `IJaxial` and `IJpolarIntegral` are extracted literally from
   the ancillary text and evaluated with a small Mathematica-arithmetic parser.
   `CCC`, `CCnorm` and the `Gint` recurrence are implemented from the file and
   checked against direct Gegenbauer integrals.
2. Every finite multiplet of Tables I and III (the (2,2,l,l+2) family) is
   evaluated exactly.  The resulting braces are compared with the independent
   radial implementation in `src/general_multipole.py`.
3. The channel operators Pi_J(12|34) are evaluated independently in Cartesian
   form: rational STF samples, explicit index contractions, and the harmonic
   decomposition of polynomials on the sphere (no 3j/6j symbols).  The exact
   contraction expansion of every channel is determined by exact linear algebra
   and checked on held-out samples.
4. The printed Cartesian couplings kappa_i of Table I are recovered exactly,
   including the zero multiplets and the family through l=9 with --full.
5. The map to the direct solver is established exactly:
       I_paper = I_solver * N(l1,m1) N(l2,m2) N(l3,m3) / N(l4,m4),
   N(l,m) = (-1)^m sqrt((2l+1)(l-m)!/(4 pi (l+m)!)) for m >= 0 and
   sqrt((2l+1)(l-|m|)!/(4 pi (l+|m|)!)) for m < 0.

Explicit limitations
--------------------
* "Every reference coefficient" means every finite multiplet requested here:
  Tables I and III.  The ancillary formulas are general, but this script makes
  no claim of an unbounded-l proof; it verifies the finite target catalog.
* `operators.wl` computes its basis by numerical matching at 120 digits.  This
  script reproduces the same exact result by exact linear algebra, which is
  stronger for the tested multiplets but still a finite check.
* The direct solver currently asserts on repeated identical tide entries; the
  normalization map is therefore tested with three distinct tides and two
  independent mode sets (one with negative m), using multilinearity.
"""

from __future__ import annotations

import argparse
import os
import random
import re
import sys
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import factorial
from pathlib import Path

import sympy as sp
from sympy.physics.wigner import wigner_3j, wigner_6j

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cartesian_stf as cs
import general_multipole as gm

DEFAULT_ANCILLARY = Path(os.environ.get("BH_CUBIC_LOVE_ANCILLARY", "/var/tmp/papers/2612.04246/anc/coefficients.wl"))

F = Fraction


# Finite target catalog (paper Tables I and III)

CORE_MULTIPLETS = (
    ("(2,2,2,2)", (2, 2, 2, 2), ()),
    ("(2,2,2,4)", (2, 2, 2, 4), ()),
    ("(2,2,2,6)", (2, 2, 2, 6), ()),
    (
        "(2,2,3,3)",
        (2, 2, 3, 3),
        (
            ((2, 0, 0, 0, 0, 3), F(208, 1002375)),
            ((1, 1, 0, 0, 1, 2), F(-16, 66825)),
            ((0, 2, 0, 0, 2, 1), F(-32, 200475)),
        ),
    ),
    # Family operator convention: the rank-(l+2) field sits in slot 3.
    (
        "(2,2,3,5)",
        (2, 2, 5, 3),
        (
            ((1, 1, 0, 1, 0, 3), F(-4 * 128, 1290056625)),
            ((0, 2, 0, 1, 1, 2), F(5 * 128, 1290056625)),
        ),
    ),
    (
        "(2,2,4,4)",
        (2, 2, 4, 4),
        (
            ((2, 0, 0, 0, 0, 4), F(35 * 32, 430018875)),
            ((1, 1, 0, 0, 1, 3), F(-66 * 32, 430018875)),
            ((0, 2, 0, 0, 2, 2), F(-10 * 32, 430018875)),
        ),
    ),
    (
        "(2,3,3,4)",
        (2, 3, 3, 4),
        (
            ((0, 0, 2, 2, 1, 1), F(-25 * 64, 1003377375)),
            ((1, 0, 1, 1, 1, 2), F(-60 * 64, 1003377375)),
            ((2, 0, 0, 0, 1, 3), F(24 * 64, 1003377375)),
        ),
    ),
    (
        "(3,3,3,3)",
        (3, 3, 3, 3),
        (
            ((3, 0, 0, 0, 0, 3), F(-2, 7239375)),
            ((1, 1, 1, 1, 1, 1), F(4, 868725)),
        ),
    ),
)

REFERENCE_ONLY = (
    ("(2,3,4,5)", (2, 3, 4, 5), ()),
    ("(2,2,3,5) canonical", (2, 2, 3, 5), ()),
    ("(2,2,5,3) reversed", (2, 2, 5, 3), ()),
)

FAMILY_KAPPA2 = {
    4: F(2048, 430448893875),
    5: F(38144, 1553777023924125),
    6: F(1553408, 18477940125875855625),
    7: F(177664, 852624951522557338125),
    8: F(868352, 2206921307214040913120625),
    9: F(446464, 761387850988844115026615625),
}


def family_multiplets() -> tuple[tuple[str, tuple[int, int, int, int], tuple], ...]:
    entries = []
    for ell, kappa2 in FAMILY_KAPPA2.items():
        kappa1 = F(-(ell + 1), 2 * ell - 1) * kappa2
        entries.append(
            (
                f"(2,2,{ell},{ell + 2})",
                (2, 2, ell + 2, ell),
                (((1, 1, 0, 1, 0, ell), kappa1), ((0, 2, 0, 1, 1, ell - 1), kappa2)),
            )
        )
    return tuple(entries)


# Literal Mathematica-arithmetic parser for coefficients.wl

_TOKEN = re.compile(r"\s*(?:(\d+)|([A-Za-z][A-Za-z0-9]*)|(\*\*|[-+*/^(),\[\]!]))")


def _extract_rhs(text: str, name: str) -> str:
    start = text.index(name + "[")
    assign = text.index(":=", start) + 2
    depth = 0
    index = assign
    while index < len(text):
        character = text[index]
        if character in "([{":
            depth += 1
        elif character in ")]}":
            depth -= 1
        elif character == ";" and depth == 0:
            return text[assign:index].strip()
        index += 1
    raise ValueError(f"unterminated definition of {name}")


def _with_body(rhs: str) -> str:
    if not rhs.startswith("With["):
        rhs = rhs[rhs.index("With[") :]
    brace = rhs.index("{")
    depth = 0
    index = brace
    while True:
        if rhs[index] == "{":
            depth += 1
        elif rhs[index] == "}":
            depth -= 1
            if depth == 0:
                break
        index += 1
    body = rhs[rhs.index(",", index) + 1 :].rstrip()
    if not body.endswith("]"):
        raise ValueError("malformed With body")
    return body[:-1].strip()


class _ExpressionParser:
    """Recursive-descent evaluator for the arithmetic subset used in the .wl file."""

    def __init__(
        self, text: str, environment: dict[str, object], functions: dict[str, object]
    ):
        self.tokens: list[tuple[str, object]] = []
        position = 0
        while position < len(text):
            match = _TOKEN.match(text, position)
            if match is None:
                if not text[position:].strip():
                    break
                raise ValueError(
                    f"unsupported token near {text[position : position + 40]!r}"
                )
            position = match.end()
            number, identifier, operator = match.groups()
            if number is not None:
                self.tokens.append(("number", int(number)))
            elif identifier is not None:
                self.tokens.append(("identifier", identifier))
            else:
                self.tokens.append(("operator", operator))
        self.position = 0
        self.environment = environment
        self.functions = functions

    def parse(self):
        value = self._expression()
        if self.position != len(self.tokens):
            raise ValueError(f"trailing tokens: {self.tokens[self.position :]}")
        return value

    def _peek(self):
        return (
            self.tokens[self.position]
            if self.position < len(self.tokens)
            else (None, None)
        )

    def _take(self):
        token = self._peek()
        self.position += 1
        return token

    def _expect(self, operator: str) -> None:
        kind, value = self._take()
        if kind != "operator" or value != operator:
            raise ValueError(f"expected {operator!r}, got {value!r}")

    def _expression(self):
        value = self._term()
        while True:
            kind, token = self._peek()
            if kind == "operator" and token in "+-":
                self._take()
                right = self._term()
                value = value + right if token == "+" else value - right
            else:
                return value

    def _starts_primary(self) -> bool:
        kind, token = self._peek()
        return (
            kind == "number"
            or kind == "identifier"
            or (kind == "operator" and token == "(")
        )

    def _term(self):
        value = self._factor()
        while True:
            kind, token = self._peek()
            if kind == "operator" and token in "*/":
                self._take()
                right = self._factor()
                value = (
                    value * right
                    if token == "*"
                    else sp.sympify(value) / sp.sympify(right)
                )
            elif self._starts_primary():
                value = value * self._factor()
            else:
                return value

    def _factor(self):
        kind, token = self._peek()
        if kind == "operator" and token in "+-":
            self._take()
            value = self._factor()
            return value if token == "+" else -value
        value = self._primary()
        kind, token = self._peek()
        if kind == "operator" and token == "^":
            self._take()
            value = value ** self._factor()
        return value

    def _primary(self):
        kind, token = self._take()
        if kind == "number":
            value = sp.Integer(token)
        elif kind == "identifier":
            if self._peek() == ("operator", "["):
                self._take()
                arguments = [self._expression()]
                while self._peek() == ("operator", ","):
                    self._take()
                    arguments.append(self._expression())
                self._expect("]")
                value = self.functions[token](*arguments)
            else:
                value = self.environment[token]
        elif kind == "operator" and token == "(":
            value = self._expression()
            self._expect(")")
        else:
            raise ValueError(f"unexpected token {token!r}")
        if self._peek() == ("operator", "!"):
            self._take()
            value = sp.factorial(value)
        return value


def _gamma_half_ratio(n: int):
    """Gamma(n + 5/2) / sqrt(pi), exactly."""
    return sp.Rational(sp.factorial(2 * n + 4), 2 ** (2 * n + 4) * sp.factorial(n + 2))


def _ccc(k1: int, k2: int, k3: int):
    """Int (x^2-1)^2 C_k1 C_k2 C_k3 dx, Eq. (E25)."""
    half = sp.Rational(k1 + k2 + k3, 2)
    if not half.is_Integer or min(k1, k2, k3) < 0 or half < max(k1, k2, k3):
        return sp.Integer(0)
    half = int(half)
    value = sp.Integer(32) * sp.factorial(half + 4)
    value /= sp.Integer(81) * (2 * half + 5) * _gamma_half_ratio(half)
    for k in (k1, k2, k3):
        value *= _gamma_half_ratio(half - k) / sp.factorial(half - k)
    return sp.cancel(value)


def _ccnorm(k: int):
    return sp.Rational(2 * sp.factorial(k + 4), 9 * sp.factorial(k) * (2 * k + 5))


@cache
def _gint(q: int, k1: int, *ks: int):
    """Gint[q, k1, ...] from coefficients.wl, Eqs. (E25)-(E26)."""
    if min((k1, *ks)) < 0:
        return sp.Integer(0)
    if q > 0:
        return (
            (k1 + 1) * _gint(q - 1, k1 + 1, *ks) + (k1 + 4) * _gint(q - 1, k1 - 1, *ks)
        ) / (2 * k1 + 5)
    if len(ks) == 2:
        return _ccc(k1, ks[0], ks[1])
    k2, k3, k4 = ks
    if (k1 + k2 + k3 + k4) % 2:
        return sp.Integer(0)
    return sum(
        (
            _ccc(k1, k2, k) * _ccc(k3, k4, k) / _ccnorm(k)
            for k in range(
                max(abs(k1 - k2), abs(k3 - k4)), min(k1 + k2, k3 + k4) + 1, 2
            )
        ),
        sp.Integer(0),
    )


def _ll(ell: int) -> int:
    return ell * (ell + 1)


def _tc(ell: int):
    return sp.Rational(
        3 * 2**ell * factorial(ell) * factorial(ell - 2), factorial(2 * ell)
    )


def _nn(n: int):
    return sp.Rational(
        2 ** (2 * n + 1) * factorial(n) ** 2 * factorial(n - 2) * factorial(n + 2),
        (2 * n + 1) * factorial(2 * n) ** 2,
    )


def _modes(ranks: tuple[int, int, int, int]) -> list[int]:
    l1, l2, l3, l4 = ranks
    return [
        n
        for n in range(
            max(2, abs(l1 - l2) + 1, abs(l3 - l4) + 1), min(l1 + l2, l3 + l4)
        )
        if (n + l1 + l2) % 2 == 1
    ]


def _as_fraction(expression) -> Fraction:
    value = sp.cancel(sp.together(sp.sympify(expression)))
    if not value.is_rational:
        raise TypeError(f"expected an exact rational, got {value}")
    return F(int(sp.numer(value)), int(sp.denom(value)))


_FUNCTIONS = {
    "Gint": _gint,
    "CCC": _ccc,
    "CCnorm": _ccnorm,
    "LL": _ll,
    "tc": _tc,
    "Nn": _nn,
    "Max": max,
    "Min": min,
    "Abs": abs,
    "Sqrt": sp.sqrt,
    "Pi": sp.pi,
}


class ReferenceCoefficients:
    """Literal evaluator of the coefficient algorithm in coefficients.wl."""

    BODY_NAMES = ("sn", "Ic", "IJaxial", "IJpolarIntegral")

    def __init__(self, path: Path):
        text = path.read_text()
        self.bodies = {
            name: _with_body(_extract_rhs(text, name)) for name in self.BODY_NAMES
        }
        self.lj = sp.Symbol("lj")
        self._redme_cache: dict[tuple[int, int, int], object] = {}
        self._x13_cache: dict[tuple[tuple[int, ...], int, int], Fraction] = {}
        self._x23_cache: dict[tuple[tuple[int, ...], int, int], Fraction] = {}
        self._ij_cache: dict[tuple[tuple[int, ...], int], Fraction] = {}
        self._braces_cache: dict[tuple[int, ...], dict[int, Fraction]] = {}
        self._ic_cache: dict[tuple[int, ...], Fraction] = {}

    def _evaluate(self, name: str, environment: dict[str, object]):
        return _ExpressionParser(self.bodies[name], environment, _FUNCTIONS).parse()

    def _body(self, name: str, l1: int, l2: int, l3: int, l4: int):
        environment = {
            "l1": l1,
            "l2": l2,
            "l3": l3,
            "l4": l4,
            "L1": _ll(l1),
            "L2": _ll(l2),
            "L3": _ll(l3),
            "L4": _ll(l4),
            "lj": self.lj,
        }
        return self._evaluate(name, environment)

    def sn(self, l1: int, l2: int, n: int):
        environment = {
            "l1": l1,
            "l2": l2,
            "n": n,
            "L1": _ll(l1),
            "L2": _ll(l2),
            "lj": self.lj,
        }
        return self._evaluate("sn", environment)

    def ic(self, ranks: tuple[int, int, int, int]) -> Fraction:
        if ranks not in self._ic_cache:
            value = sp.cancel(sp.together(self._body("Ic", *ranks)))
            self._ic_cache[ranks] = _as_fraction(value)
        return self._ic_cache[ranks]

    def ijofL(self, ranks: tuple[int, int, int, int], kind: str):
        if kind == "axial":
            return sp.cancel(sp.together(self._body("IJaxial", *ranks)))
        l1, l2, l3, l4 = ranks
        total = self._body("IJpolarIntegral", *ranks)
        for n in _modes(ranks):
            total += (
                self.sn(l1, l2, n)
                * self.sn(l3, l4, n)
                / (_nn(n) * (n * (n + 1) - self.lj))
            )
        return sp.cancel(sp.together(total))

    def ij(self, ranks: tuple[int, int, int, int], spin: int) -> Fraction:
        key = (ranks, spin)
        if key not in self._ij_cache:
            kind = "axial" if (ranks[0] + ranks[1] + spin) % 2 else "polar"
            expression = self.ijofL(ranks, kind).subs(self.lj, _ll(spin))
            self._ij_cache[key] = _as_fraction(sp.cancel(expression))
        return self._ij_cache[key]

    def redme(self, li: int, lj_: int, spin: int):
        key = (li, lj_, spin)
        if key not in self._redme_cache:
            prefactor = sp.sqrt(
                sp.Integer((2 * li + 1) * (2 * lj_ + 1) * (2 * spin + 1)) / (4 * sp.pi)
            )
            if (li + lj_ + spin) % 2 == 0:
                value = prefactor * wigner_3j(li, lj_, spin, 0, 0, 0)
            else:
                value = (
                    -sp.I
                    * sp.sqrt(_ll(li) * _ll(lj_))
                    * prefactor
                    * wigner_3j(li, lj_, spin, -1, 1, 0)
                )
            self._redme_cache[key] = sp.simplify(value)
        return self._redme_cache[key]

    def x13(self, ranks: tuple[int, int, int, int], jp: int, spin: int) -> Fraction:
        key = (ranks, jp, spin)
        if key not in self._x13_cache:
            l1, l2, l3, l4 = ranks
            sixj = wigner_6j(l1, l2, spin, l4, l3, jp)
            if sixj == 0:
                self._x13_cache[key] = F(0)
            else:
                value = sp.simplify(
                    (-1) ** (l2 + l3)
                    * (2 * spin + 1)
                    * sixj
                    * self.redme(l1, l3, jp)
                    * self.redme(l2, l4, jp)
                    / (self.redme(l1, l2, spin) * self.redme(l3, l4, spin))
                )
                self._x13_cache[key] = _as_fraction(value)
        return self._x13_cache[key]

    def x23(self, ranks: tuple[int, int, int, int], jp: int, spin: int) -> Fraction:
        key = (ranks, jp, spin)
        if key not in self._x23_cache:
            l1, l2, l3, l4 = ranks
            sixj = wigner_6j(l2, l1, spin, l4, l3, jp)
            if sixj == 0:
                self._x23_cache[key] = F(0)
            else:
                value = sp.simplify(
                    (-1) ** (l2 + l3 + spin)
                    * (2 * spin + 1)
                    * sixj
                    * self.redme(l2, l3, jp)
                    * self.redme(l1, l4, jp)
                    / (self.redme(l1, l2, spin) * self.redme(l3, l4, spin))
                )
                self._x23_cache[key] = _as_fraction(value)
        return self._x23_cache[key]

    def braces(self, ranks: tuple[int, int, int, int]) -> dict[int, Fraction]:
        if ranks in self._braces_cache:
            return self._braces_cache[ranks]
        result: dict[int, Fraction] = {}
        l1, l2, l3, l4 = ranks
        for spin in cs.channels(ranks):
            if sum(ranks) % 2:
                result[spin] = F(0)
                continue
            if (
                sp.simplify(self.redme(l1, l2, spin)) == 0
                or sp.simplify(self.redme(l3, l4, spin)) == 0
            ):
                result[spin] = F(0)
                continue
            value = self.ij(ranks, spin)
            if (l1 + l2 + spin) % 2 == 0:
                value += self.ic(ranks)
            for jp in cs.channels((l1, l3, l2, l4)):
                kernel = self.x13(ranks, jp, spin)
                if kernel:
                    value += kernel * self.ij((l1, l3, l2, l4), jp)
            for jp in cs.channels((l2, l3, l1, l4)):
                kernel = self.x23(ranks, jp, spin)
                if kernel:
                    value += kernel * self.ij((l2, l3, l1, l4), jp)
            result[spin] = value
        self._braces_cache[ranks] = result
        return result

    def coefficient(self, ranks: tuple[int, int, int, int], spin: int):
        multiplicity = 1
        for count in Counter(ranks).values():
            multiplicity *= factorial(count)
        return sp.Rational(self.braces(ranks)[spin], 8 * multiplicity) / sp.pi

    def pij(self, t1, t2, t3, t4, spin: int):
        li, mi = t1
        lj_, mj = t2
        lk, mk = t3
        ll, ml = t4
        if spin not in cs.channels((li, lj_, lk, ll)) or abs(mi + mj) > spin:
            return sp.Integer(0)
        return sp.simplify(
            (-1) ** (mi + mj)
            * self.redme(li, lj_, spin)
            * self.redme(lk, ll, spin)
            * wigner_3j(li, lj_, spin, mi, mj, mk + ml)
            * wigner_3j(lk, ll, spin, mk, ml, mi + mj)
        )


def reference_response(reference: ReferenceCoefficients, tides, l4: int):
    """I_{l4} of Eq. (general) for three labelled tides Y_{l_i m_i}."""
    t1, t2, t3 = tides
    m4 = t1[1] + t2[1] + t3[1]
    if abs(m4) > l4 or (t1[0] + t2[0] + t3[0] + l4) % 2:
        return sp.Integer(0)
    outgoing = (l4, -m4)
    ranks = (t1[0], t2[0], t3[0], l4)
    polar = sum(
        (
            reference.pij(t1, t2, t3, outgoing, spin)
            for spin in cs.channels(ranks)
            if (t1[0] + t2[0] + spin) % 2 == 0
        ),
        sp.Integer(0),
    )
    total = reference.ic(ranks) * polar
    for pair in ((t1, t2, t3), (t1, t3, t2), (t2, t3, t1)):
        pairing = (pair[0][0], pair[1][0], pair[2][0], l4)
        for spin in cs.channels(pairing):
            angular = reference.pij(pair[0], pair[1], pair[2], outgoing, spin)
            if sp.simplify(angular) != 0:
                total += angular * reference.ij(pairing, spin)
    return sp.simplify((-1) ** m4 * total)


def harmonic_norm(ell: int, m: int):
    """N_{lm} = Y_{lm} / tilde{Y}_{lm} in the solver convention."""
    absolute = abs(m)
    value = sp.sqrt(
        sp.Integer((2 * ell + 1) * factorial(ell - absolute))
        / (4 * sp.pi * factorial(ell + absolute))
    )
    return (-1) ** m * value if m >= 0 else value


def solver_to_paper(value, tides, l4: int):
    m4 = sum(m for _, _, m in tides)
    factor = sp.prod([harmonic_norm(ell, m) for _, ell, m in tides]) / harmonic_norm(
        l4, m4
    )
    return sp.simplify(value * factor)


# Checks


@dataclass
class Report:
    checks: int = 0
    channels: int = 0
    operators: int = 0
    couplings: int = 0
    solver_cases: int = 0


def check_parser_integrals(reference: ReferenceCoefficients, report: Report) -> None:
    x = sp.Symbol("x")
    for triple in ((0, 0, 0), (0, 1, 1), (1, 1, 2), (2, 2, 2), (1, 3, 2)):
        direct = sp.integrate(
            sp.expand(
                (x**2 - 1) ** 2
                * sp.prod([sp.gegenbauer(k, sp.Rational(5, 2), x) for k in triple])
            ),
            (x, -1, 1),
        )
        assert _as_fraction(_ccc(*triple)) == _as_fraction(direct), triple
        report.checks += 1
    for arguments in ((0, 1, 1, 2), (0, 1, 2, 2), (1, 1, 1, 2)):
        direct = sp.integrate(
            sp.expand(
                (x**2 - 1) ** 2
                * sp.prod([sp.gegenbauer(k, sp.Rational(5, 2), x) for k in arguments])
            ),
            (x, -1, 1),
        )
        assert _as_fraction(_gint(0, *arguments)) == _as_fraction(direct), arguments
        report.checks += 1
    assert _as_fraction(_gint(1, 1, 1, 1, 2)) == _as_fraction(
        sp.integrate(
            sp.expand(
                x
                * (x**2 - 1) ** 2
                * sp.prod(
                    [sp.gegenbauer(k, sp.Rational(5, 2), x) for k in (1, 1, 1, 2)]
                )
            ),
            (x, -1, 1),
        )
    )
    report.checks += 1
    assert reference.ic((2, 2, 3, 3)) == F(2048, 75)
    report.checks += 1
    ell = 3
    n5 = F(64, 10395)
    paper = {
        2: n5
        * F(
            10 * (ell**2 * (ell + 3) ** 2 + 20 * ell * (ell + 3) + 144),
            (ell - 1) * (ell + 4),
        ),
        4: n5
        * F(
            -52 * (11 * ell**2 * (ell + 3) ** 2 + 122 * ell * (ell + 3) + 1136),
            45 * (ell - 1) * (ell + 4),
        ),
    }
    for spin, expected in paper.items():
        exchange = sp.cancel(
            sp.together(
                reference.sn(2, 2, 3)
                * reference.sn(ell, ell + 2, 3)
                / (_nn(3) * (12 - _ll(spin)))
            )
        )
        assert _as_fraction(exchange.subs(reference.lj, _ll(spin))) == expected, spin
        report.checks += 1
    print(
        "  literal parser: CCC/Gint vs direct Gegenbauer integrals, Ic, sn: OK",
        flush=True,
    )


def check_reference_vs_general(
    reference: ReferenceCoefficients, multiplets, report: Report
) -> None:
    for label, ranks, _ in multiplets:
        parsed = reference.braces(ranks)
        for kind in ("EEEE", "BBBB"):
            independent = gm.channels(kind, ranks)
            assert set(parsed) == set(independent), (
                label,
                kind,
                set(parsed),
                set(independent),
            )
            for spin, value in parsed.items():
                assert value == independent[spin], (
                    label,
                    kind,
                    spin,
                    value,
                    independent[spin],
                )
                report.channels += 1
    print(
        f"  reference braces vs general_multipole.channels (EEEE and BBBB): {report.channels} channels OK",
        flush=True,
    )


def check_channel_operators(multiplets, report: Report) -> None:
    for label, ranks, _ in multiplets:
        for spin in cs.channels(ranks):
            operator = cs.channel_operator(ranks, spin)
            assert all(
                isinstance(coefficient, Fraction)
                for coefficient in operator.coefficients
            )
            cs.channel_operator_verify(operator, sample_count=4)
            report.operators += 1
        print(f"  channel operators {label}: OK", flush=True)


def _physical_configuration(ranks, rng) -> tuple:
    tensors = {rank: cs.random_stf(rank, rng) for rank in set(ranks)}
    return tuple(tensors[rank] for rank in ranks)


def check_cartesian_couplings(
    reference: ReferenceCoefficients, multiplets, report: Report
) -> None:
    for label, ranks, operators in multiplets:
        multiplicity = 1
        for count in Counter(ranks).values():
            multiplicity *= factorial(count)
        rng = random.Random(7000 + sum(ranks))
        configurations = [
            _physical_configuration(ranks, rng) for _ in range(len(operators) + 3)
        ]
        braces = reference.braces(ranks)
        channel_operators = {
            spin: cs.channel_operator(ranks, spin)
            for spin, brace in braces.items()
            if brace
        }
        values = []
        for tensors in configurations:
            value = F(0)
            for spin, brace in braces.items():
                if not brace:
                    continue
                operator = channel_operators[spin]
                contraction = sum(
                    (
                        coefficient * cs.contract(graph, tensors)
                        for coefficient, graph in zip(
                            operator.coefficients, operator.graphs, strict=True
                        )
                    ),
                    F(0),
                )
                value += brace * contraction / (8 * multiplicity)
            values.append(value)
        if not operators:
            assert all(value == 0 for value in values), (label, values)
            report.couplings += 1
            print(f"  couplings {label}: zero OK", flush=True)
            continue
        matrix = sp.Matrix(
            [
                [cs.contract(graph, tensors) for graph, _ in operators]
                for tensors in configurations
            ]
        )
        solution, free = matrix.gauss_jordan_solve(sp.Matrix(values))
        assert not free, (
            label,
            "operator basis not independent on physical configurations",
        )
        computed = tuple(_as_fraction(solution[i]) for i in range(len(operators)))
        expected = tuple(kappa for _, kappa in operators)
        assert computed == expected, (label, computed, expected)
        report.couplings += len(operators)
        joined = ", ".join(str(value) for value in computed)
        print(f"  couplings {label}: {joined} OK", flush=True)


def check_direct_solver(reference: ReferenceCoefficients, report: Report) -> None:
    from solver import compute_cubic_obstruction

    cases = (
        (((2, 1), (2, 2), (3, 1)), 5),
        (((2, 2), (3, -1), (4, 2)), 5),
    )
    for tides, l4 in cases:
        solver = compute_cubic_obstruction(
            [("E", ell, m) for ell, m in tides], (1, 1, 1), l4
        )
        solver_value = sp.sympify(str(solver["I_phi"][0]))
        assert str(solver["I_phi"][1]) == "0"
        general = gm.obstruction(
            [("E", ell, m) for ell, m in tides], l4, "E", powers=(1, 1, 1)
        )
        assert _as_fraction(general[0]) == _as_fraction(solver_value), (
            tides,
            general,
            solver_value,
        )
        assert general[1] == 0
        paper = reference_response(reference, tides, l4)
        mapped = solver_to_paper(solver_value, [("E", ell, m) for ell, m in tides], l4)
        assert sp.simplify(paper - mapped) == 0, (tides, paper, mapped)
        report.solver_cases += 1
        print(f"  direct solver map {tides} -> l={l4}: OK", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="also verify the (2,2,l,l+2) family through l=9",
    )
    parser.add_argument(
        "--skip-solver",
        action="store_true",
        help="skip the direct-solver normalization check",
    )
    parser.add_argument(
        "--ancillary",
        type=Path,
        default=None,
        help="path to coefficients.wl from arXiv:2612.04246 (or set BH_CUBIC_LOVE_ANCILLARY)",
    )
    arguments = parser.parse_args()
    ancillary = arguments.ancillary if arguments.ancillary is not None else DEFAULT_ANCILLARY
    if not ancillary.exists():
        if arguments.ancillary is not None:
            raise SystemExit(f"reference ancillary not found: {ancillary}")
        print(f"SKIP external arXiv:2612.04246 ancillary not found at {ancillary}; pass --ancillary PATH to run.")
        return
    reference = ReferenceCoefficients(ancillary)
    multiplets = list(CORE_MULTIPLETS)
    if arguments.full:
        multiplets += list(family_multiplets())
    reference_multiplets = multiplets + list(REFERENCE_ONLY)
    report = Report()
    print(f"reference: {ancillary}")
    print("== literal coefficients.wl evaluation ==", flush=True)
    check_parser_integrals(reference, report)
    check_reference_vs_general(reference, reference_multiplets, report)
    print("== independent Cartesian channel operators ==", flush=True)
    check_channel_operators(multiplets, report)
    print("== exact Table I Cartesian couplings ==", flush=True)
    check_cartesian_couplings(reference, multiplets, report)
    if not arguments.skip_solver:
        print("== direct solver normalization map ==", flush=True)
        check_direct_solver(reference, report)
    print(flush=True)
    print("Summary", flush=True)
    print(f"  Table I/family multiplets: {len(multiplets)}", flush=True)
    print(f"  reference-only multiplets: {len(REFERENCE_ONLY)}", flush=True)
    print(
        f"  reference angular/radial channels compared (EEEE+BBBB): {report.channels}",
        flush=True,
    )
    print(
        f"  channel operators exactly expanded and sample-verified: {report.operators}",
        flush=True,
    )
    print(f"  printed Cartesian couplings recovered: {report.couplings}", flush=True)
    print(f"  direct-solver normalization cases: {report.solver_cases}", flush=True)
    print("  radial/tensor map: I_paper = I_solver * N1 N2 N3 / N_out", flush=True)
    print(
        "  symmetrization: channelOperator uses sum over equal-rank leg permutations;",
        flush=True,
    )
    print(
        "                  physical kappa_i = sum_J braces_J c_Ji / (8 * multiplicity).",
        flush=True,
    )
    print(
        "  NOTE: finite target catalog only; coefficients.wl is an algorithm, not a table.",
        flush=True,
    )


if __name__ == "__main__":
    main()
