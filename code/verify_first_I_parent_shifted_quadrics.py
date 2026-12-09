"""Verify (GP5)–(GP7) by polarization and mixed Pfaffians in the original tensor frame."""

from itertools import combinations_with_replacement, permutations
from fractions import Fraction
from math import ceil
from time import monotonic
import resource
import signal
import sympy as sp
from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_reflected_regular_points import archive

CERT = "certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz"
SOURCE = "research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json"


def verify():
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    deadline = monotonic() + 600

    def stage():
        seconds = deadline - monotonic()
        assert seconds > 0
        signal.alarm(min(120, ceil(seconds)))

    stage()
    cert = archive(CERT)
    physical = cert["fresh_actual_regular_tensor_source"]
    frame = cert["fresh_four_tensor_parent_kernel_and_projection"]
    shifted = cert["fresh_exact_ghost_shift_and_row_column_Q2_frame"]
    field = Field(*map(sp.Symbol, physical["parameters"]))
    ring = field.context
    n, u, A, C, _ = ring.gens()

    def poly(terms):
        return ring.from_dict({tuple(m): fmpq(v) for m, v in terms})

    def rational(value):
        return field(
            GaussianMultivariateFraction(
                field.native,
                poly(value["real"]),
                poly(value["imag"]),
                poly(value["den"]),
            )
        )

    def integer(value):
        assert not value["imag"] and poly(value["den"]) == 1
        return poly(value["real"])

    def bound(v):
        assert len(v) <= 100000 and max(v.degrees()) <= 24000
        assert all(
            abs(int(t.numerator)).bit_length() <= 40000
            and int(t.denominator).bit_length() <= 40000
            for t in v.coeffs()
        )
        return v

    products = 0

    def multiply(x, y):
        nonlocal products
        products += 1
        assert products + field.multiplications <= 1000000
        return bound(x * y)

    D = integer(cert["actual_common_original_phase_CSS_clearing_polynomial"])
    src = [
        [rational(v) for v in row]
        for row in physical["original_phase_from_actual_C_phase"]
    ]
    basis = [
        [rational(v) for v in row]
        for row in frame["actual_C_phase_from_four_tensor_coefficients"]
    ]
    vectors = []
    gcds = []
    for h in range(4):
        column = []
        for row in src:
            c = sum((x * b[h] for x, b in zip(row, basis) if x and b[h]), field.zero)
            assert not c.imag
            multiplier, remainder = divmod(D, c.den)
            assert not remainder
            column.append(multiply(c.real, multiplier))
        vectors.append(column)

    F = A**3 + A * C * u + u
    vectors[2] = [
        bound(multiply(F, x) + multiply(A**2, y))
        for x, y in zip(vectors[2], vectors[3])
    ]
    # Remove the content before forming any bilinear coefficient.
    for h, column in enumerate(vectors):
        g = ring.constant(0)
        for x in column:
            g = g.gcd(x)
        gcds.append(g)
        vectors[h] = [x // g for x in column]

    q = archive(SOURCE)
    source = (
        q["known_six_quadrics"]
        + [row["quadric"] for row in q["records"]]
        + [q["reflected_quadric"]]
    )
    ctx = fmpq_mpoly_ctx.get(tuple("v" + str(j) for j in range(12)) + ("x", "y", "t"))
    cols = list(map(tuple, shifted["quadratic_monomials"]))
    rows = shifted["primitive_coefficient_matrix"]
    for i, expr in enumerate(source):
        stage()
        coeffs = [[ring.constant(0) for _ in range(12)] for _ in range(12)]
        exponent = cert["actual_original_Q_extra_unit_u_powers"][i]
        for m, v in fmpq_mpoly(expr, ctx).terms():
            a, b = [j for j in range(12) for _ in range(m[j])]
            assert exponent >= m[14]
            coeffs[a][b] += (
                v
                * n ** (m[12] + m[13])
                * (u * u + 1) ** m[14]
                * u ** (exponent - m[14])
            )
        # Evaluate bilinear coefficients using the original forms, retaining
        # the common phase-column factors outside the products.
        images = [
            [
                sum(
                    (multiply(x, y) for x, y in zip(row, col) if x and y),
                    ring.constant(0),
                )
                for row in coeffs
            ]
            for col in vectors
        ]
        left_content = multiply(
            integer(cert["actual_original_polynomial_Q_contents"][i]),
            integer(shifted["actual_row_contents_after_ghost_shift"][i]),
        )
        for a, b in combinations_with_replacement(range(4), 2):
            indices = tuple(int(h == a) + int(h == b) for h in range(4))
            terms = [(a, b)] if a == b else [(a, b), (b, a)]
            val = bound(
                sum(
                    (
                        multiply(x, y)
                        for m, j in terms
                        for x, y in zip(vectors[m], images[j])
                        if x and y
                    ),
                    ring.constant(0),
                )
            )
            if a == b == 2:
                assert not val
                continue
            j = cols.index(indices)
            rhs = integer(rows[i][j])
            factor = multiply(
                left_content, integer(shifted["actual_column_contents"][j])
            )
            denom = multiply(gcds[a], gcds[b])
            g = denom.gcd(factor)
            assert multiply(val, denom // g) == multiply(rhs, factor // g), (i, j)
        print("original fifteen quadratic rows", i + 1, "of 15", flush=True)
    assert len(source) == 15 and len(cols) == 9
    print("PASS all 150 characteristic-zero quadratic coefficients", flush=True)

    # Compute the original 6x6 Pfaffian before the ghost shift. Taking the
    # content from each phase matrix makes its mixed Pfaffians small.
    stage()
    Cbasis = physical["actual_C_basis"]
    phases = []
    scales = []
    pairs = list(combinations_with_replacement(range(6), 2))
    for h in range(4):
        entries = {}
        for a, b in pairs:
            if a == b:
                continue
            c = sum(
                (
                    rational(mat[a][b]) * basis[j][h]
                    for j, mat in enumerate(Cbasis)
                    if basis[j][h] and (mat[a][b]["real"] or mat[a][b]["imag"])
                ),
                field.zero,
            )
            assert not c.imag
            factor, rem = divmod(D, c.den)
            assert not rem
            entries[a, b] = multiply(c.real, factor)
        scale = ring.constant(0)
        for value in entries.values():
            scale = scale.gcd(value)
        assert scale
        scales.append(scale)
        phases.append({pair: value // scale for pair, value in entries.items()})

    def matchings(indices):
        if not indices:
            yield 1, ()
            return
        for j in range(1, len(indices)):
            for sign, rest in matchings(indices[1:j] + indices[j + 1 :]):
                yield (-1) ** (j + 1) * sign, ((indices[0], indices[j]),) + rest

    primitive = {
        tuple(m): integer(v)
        for m, v in cert[
            "fresh_original_polynomial_P_divided_by_actual_parameter_content"
        ]
    }
    p_content = integer(cert["actual_original_P_parameter_content"])
    assert len(primitive) == 4 and p_content
    for triple in combinations_with_replacement(range(4), 3):
        stage()
        coefficient = ring.constant(0)
        for sign, pairs in matchings(tuple(range(6))):
            for indices in set(permutations(triple)):
                x, y, z = [phases[h][pair] for h, pair in zip(indices, pairs)]
                if x and y and z:
                    coefficient = bound(
                        coefficient + sign * multiply(multiply(x, y), z)
                    )
        powers = tuple(triple.count(h) for h in range(4))
        den = multiply(
            multiply(scales[triple[0]], scales[triple[1]]), scales[triple[2]]
        )
        g = den.gcd(p_content)
        assert multiply(coefficient, den // g) == multiply(
            primitive.get(powers, ring.constant(0)), p_content // g
        ), powers
    assert all(m[0] >= 2 and sum(m) == 3 for m in primitive)
    stage()
    witnesses = cert["fresh_proper_nonzero_minor_and_all_gate_witnesses"]
    rank_gate = cert["fresh_actual_rank8_factored_minor_gate"]
    gates = [D, F]
    for values in (
        cert["actual_original_polynomial_Q_contents"],
        shifted["actual_row_contents_after_ghost_shift"],
        shifted["actual_column_contents"],
    ):
        gates.extend(integer(v) for v in values)
    gates.extend(
        poly(entry["den"])
        for row in frame["actual_C_phase_from_four_tensor_coefficients"]
        for entry in row
    )
    scalars = (
        rank_gate["initial_original_to_primitive_row_scales"]
        + rank_gate["final_diagonal_pivot_scalars"]
    )
    for step in rank_gate["exact_cross_elimination_then_primitive_records"]:
        scalars.append(step["cross_pivot_scalar"])
        scalars.extend(
            item["row_primitive_scale"] for item in step["cross_then_primitive_updates"]
        )
    for value in scalars:
        assert not value["imag"]
        gates.extend([poly(value["real"]), poly(value["den"])])

    p = witnesses["p"]
    assert p == 1009 and witnesses["actual9Q_minor_row_indices"] == list(range(9))
    assert witnesses["actual9Q_minor_column_indices"] == list(range(9))
    assert [w["label"] for w in witnesses["proper_rational_seeds"]] == [
        "generic",
        "L",
        "Mplus",
        "Mminus",
    ]
    for w in witnesses["proper_rational_seeds"]:
        point = [Fraction(v) for v in w["exact_rational_parameters"]]
        n0, u0, _, _, k0 = point
        t0 = u0 + 1 / u0
        assert k0**2 != 1 and n0 not in (-1, 0, 1, 3) and t0 * (t0**2 - 4)
        branch = {
            "generic": 0,
            "L": n0 + 1 - t0**2,
            "Mplus": n0 - 1 - t0,
            "Mminus": n0 - 1 + t0,
        }
        assert branch[w["label"]] == 0
        mod_point = [v.numerator * pow(v.denominator, -1, p) % p for v in point]
        assert mod_point == w["proper_mod_parameters"]

        def residue(f):
            v = f(*mod_point)
            return int(v.numerator) * pow(int(v.denominator), -1, p) % p

        assert all(residue(gate) for gate in gates)
        matrix = nmod_mat([[residue(integer(v)) for v in row] for row in rows[:9]], p)
        assert int(matrix.det()) == w["selected9Q_minor_det_mod_p"] != 0
    print("PASS indexed minor and nonzero gates at all four rational witnesses")
    assert monotonic() < deadline
    signal.alarm(0)
    print(
        "PASS 20 cubic coefficients of the original Pfaffian; all four nonzero terms contain phi0 squared"
    )


if __name__ == "__main__":
    verify()
