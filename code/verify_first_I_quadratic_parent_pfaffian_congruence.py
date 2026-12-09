"""Check the unit-column congruence reducing the original 495 Pfaffians to 165.

This checks the alternating pencil over Q[r,s] in every phase coefficient.
The expanded row fingerprints are a separate part of the publication audit.
"""

from itertools import combinations

from flint import fmpq, fmpq_mpoly_ctx

from first_I_reflected_regular_points import archive


RING = fmpq_mpoly_ctx.get(("r", "s"))
CERT = (
    "certificates/first_I_diagonal_general_quadratic_parent_"
    "J_quotient_global_polynomial_seven_and_full495_source.json.gz"
)


def polynomial(terms):
    return RING.from_dict({tuple(powers): fmpq(coeff) for powers, coeff in terms})


def verify():
    cert = archive(CERT)
    g = cert["fresh_actual_J_quotient_original_source"][
        "actual_parent_common_kernel_g_div_i"
    ]
    pencil = cert["fresh_original_threeL_even_odd_reduction_to_two_targets"][
        "actual_polynomial_C"
    ]
    kernel = []
    common = RING.constant(1)
    for entry in g:
        assert not entry["imag"]
        num, den = polynomial(entry["real"]), polynomial(entry["den"])
        assert den
        common *= den // common.gcd(den)
        kernel.append((num, den))
    v = [num * (common // den) for num, den in kernel]
    r, s = RING.gens()
    assert len(v) == 12 and v[10]
    # Scaling g, and then changing the tenth (zero-indexed) basis vector,
    # must remain invertible on the original open, including n=1.
    for value in [common, v[10]]:
        assert all(
            f / f.leading_coefficient() in (s, s - 1, r * r * s - 1)
            for f, _ in value.factor()[1]
        )

    assert len(pencil) == 12 and all(len(row) == 12 for row in pencil)
    assert all(len(entry) == 7 for row in pencil for entry in row)
    for phase in range(7):
        matrix = []
        for row in pencil:
            entries = [column[phase] for column in row]
            assert all(not e["imag"] and polynomial(e["den"]) == 1 for e in entries)
            matrix.append([polynomial(e["real"]) for e in entries])
        for i, row in enumerate(matrix):
            assert all(value == -matrix[j][i] for j, value in enumerate(row))
            assert not sum((value * w for value, w in zip(row, v)), RING.constant(0))

    # In the basis with e_10 replaced by v, the 10th row and column vanish.
    # Its determinant is v[10]. Exterior powers give equality of Pfaffian ideals.
    labels = cert["fresh_full495Pf_via_actual_unit_kernel"]["original_Pf_labels"]
    assert len(labels) == 495 and set(map(tuple, labels)) == set(
        combinations(range(12), 8)
    )
    assert sum(10 not in label for label in labels) == 165
    print(
        "PASS: seven alternating matrices, all 84 kernel equations, and "
        "unit determinant; the 165 Pfaffians generate the full 495 ideal on the open."
    )


if __name__ == "__main__":
    verify()
