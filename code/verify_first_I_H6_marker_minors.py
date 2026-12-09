"""Verify (H61)–(H63) on both H6 fields by three exact column replacements.

Divisibility in Q[k,tau] proves the zero identities before specialization.
Residue points are used only to certify units in the two number fields.
"""

from functools import cache

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpq_poly, fmpz_poly

from first_I_pencil_boundary_field import fresh_quotients
from first_I_reflected_regular_points import archive


PLANE = fmpq_mpoly_ctx.get(("k", "tau"))
PENCIL = fmpq_mpoly_ctx.get(("k", "tau", "u"))


def coefficients(expression):
    """Collect coefficients in u with the same k,tau coordinates as H6."""
    groups = {}
    for (k, tau, u), value in fmpq_mpoly(expression, PENCIL).terms():
        groups.setdefault(u, {})[k, tau] = value
    return [
        PLANE.from_dict(groups.get(i, {})) for i in range(max(groups, default=0) + 1)
    ]


def cleared(coeffs, degree, numerator, denominator):
    assert len(coeffs) <= degree + 1
    return sum(
        (
            coeff * numerator**i * denominator ** (degree - i)
            for i, coeff in enumerate(coeffs)
        ),
        PLANE.constant(0),
    )


def verify_field(record, gate, units, numerator, denominator, old_roots):
    polynomial = fmpz_poly(record["field_polynomial"])
    assert polynomial.degree() == record["field_degree"]
    assert polynomial.factor()[1] == [(polynomial, 1)]
    a = fmpz_poly(record["tau_numerator"])
    b = fmpz_poly(record["tau_denominator"])
    degree = gate.degrees()[1]
    k = fmpz_poly([0, 1])
    evaluation = fmpz_poly([])
    for (i, j), coeff in gate.terms():
        assert coeff.denominator == 1
        evaluation += int(coeff) * k**i * a**j * b ** (degree - j)
    assert not (fmpq_poly(evaluation) % fmpq_poly(polynomial))

    point = record["witness"]
    p = point["prime"]
    assert p == 1019
    x, y = point["reflected_point"]
    assert int(polynomial(x)) % p == 0 and int(polynomial.leading_coefficient()) % p
    assert int(b(x)) % p and int(a(x) - y * b(x)) % p == 0

    def residue(value):
        return int(value.numerator) * pow(int(value.denominator), -1, p) % p

    assert all(residue(unit(x, y)) for unit in units)
    ratio = residue(numerator(x, y)) * pow(residue(denominator(x, y)), -1, p) % p
    assert residue(old_roots(x, y, ratio))
    return record["field_degree"], ratio


def verify():
    geom, table, _ = fresh_quotients()
    assert geom["matrix_E6x8"][-1] == ["1", "-u", "0", "0", "0", "0", "0", "0"]
    assert len(geom["matrix_E6x8"]) == 6 and all(
        len(row) == 8 for row in geom["matrix_E6x8"]
    )
    points = archive("research_inputs/first_I_pencil_gate_points_discovery.json")[
        "records"
    ]
    gate_rows = [row for row in points if row["label"] == "H6"]
    assert sorted(row["curve"] for row in gate_rows) == [15, 38]
    gate = fmpq_mpoly(gate_rows[0]["H"], PLANE)
    assert gate == fmpq_mpoly(gate_rows[1]["H"], PLANE)
    quotients = [coefficients(row["primitive_quotient"]) for row in table["records"]]
    assert len(quotients) == 15
    c, b, a = quotients[0]
    f, e, d = quotients[1]
    raw_num, raw_den = d * c - a * f, a * e - d * b
    factor = raw_num.gcd(raw_den)
    num, den = raw_num / factor, raw_den / factor
    assert den and all(not divmod(cleared(q, 2, num, den), gate)[1] for q in quotients)

    # All entries of the same scaled matrix use den, including constant entries.
    matrix = [
        [divmod(cleared(coefficients(s), 1, num, den), gate)[1] for s in row]
        for row in geom["matrix_E6x8"][:5]
    ]

    @cache
    def minor(cols):
        if not cols:
            return PLANE.constant(1)
        row = matrix[5 - len(cols)]
        value = sum(
            (
                (-1) ** i * row[col] * minor(cols[:i] + cols[i + 1 :])
                for i, col in enumerate(cols)
            ),
            PLANE.constant(0),
        )
        return divmod(value, gate)[1]

    # The cofactor row of column 1 annihilates columns 0,2,3,4 identically.
    # The other three entries are exactly these three replaced determinants.
    assert all(not minor((0, j, 2, 3, 4)) for j in (5, 6, 7))
    pivot = minor((0, 1, 2, 3, 4))
    units = [a, raw_den, den, pivot]
    frozen = archive("research_inputs/first_I_pencil_quotient_discovery.json.gz")
    old_roots = fmpq_mpoly(frozen["two_quotient_probe"]["known_root_product"], PENCIL)
    fields = archive("research_inputs/first_I_pencil_gate_intersections.json")[
        "records"
    ]
    result = [
        verify_field(r, gate, units, num, den, old_roots)
        for r in fields
        if r["gate"] == "H6"
    ]
    assert sorted(result) == [(56, 411), (141, 732)]
    print(
        "PASS H6: fifteen quadratics and three marker minors vanish modulo H6; "
        "pivot and denominators are units at all 56+141 embeddings."
    )


if __name__ == "__main__":
    verify()
