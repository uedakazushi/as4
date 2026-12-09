"""Check the last rank-two obstruction using the three stored CY equations."""

import json
from functools import reduce
from pathlib import Path

import sympy as sp
from flint import fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = (
    ROOT
    / "certificates/cy_zero_commutators_four_simple_singular_rank_two_excluded_certificate.json"
)


def verify():
    g, lam = sp.symbols("g lam")
    data = json.loads(CERTIFICATE.read_text())
    branch = data["coverage"]["Fzero_g_nonroot"]["G3"]
    equations = [sp.Poly(p, g, lam, domain=sp.ZZ) for p in branch["CY_polynomials"]]
    assert len(equations) == 3

    # A common zero makes the first two polynomials' resultant vanish.
    ring = fmpz_mpoly_ctx.get(("g", "lam"))
    _, parameter = ring.gens()
    first, second = [
        ring.from_dict({m: int(c) for m, c in p.terms()}) for p in equations[:2]
    ]
    resultant = first.resultant(second, "g")
    factors = (
        parameter**45
        * (parameter + 1) ** 59
        * (parameter - 1) ** 10
        * (parameter + 2) ** 5
        * (2 * parameter + 1) ** 5
    )
    assert (
        resultant
        and resultant * factors.leading_coefficient()
        == factors * resultant.leading_coefficient()
    )

    # After removing 0 and -1, the three original equations force a forbidden g.
    for value, root in [
        (1, sp.Rational(1, 8)),
        (-2, -sp.Rational(1, 8)),
        (-sp.S.Half, 0),
    ]:
        fiber = [
            sp.Poly(p.as_expr().subs(lam, value), g, domain=sp.QQ) for p in equations
        ]
        common = reduce(sp.gcd, fiber).monic()
        assert common.as_expr() == g - root
        assert (g * (8 * g - lam) * (8 * g - lam - 1)).subs({g: root, lam: value}) == 0
    print("PASS: degree-124 resultant and all three nonroot exclusions")


if __name__ == "__main__":
    verify()
