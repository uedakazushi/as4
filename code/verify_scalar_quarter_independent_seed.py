"""An independent AS4 seed at Q=b^2+c^2 (math revision 475).

Reconstruct the single QBZ1 point with k=i*sqrt(5), omega=1 and the
positive sqrt(7) sign.  No candidate-cover verifier, Pfaffian membership
witness, elimination program, F regularity theorem, or external asset is
loaded.  The imported modules have no unguarded verification runs.

The checks concern one algebra: original quadratic-dual dimensions through
degree five, the original cyclic tensor and its apolar pairings, and all
eleven Koszul-filtration colon identities over a quadratic etale algebra.
They do not certify the classification of all points on this projection.

Run from the repository root, for example with a task-budget time limit:
    timeout 120s python3 -u code/verify_scalar_quarter_independent_seed.py
The final JSON is written to stdout only; no existing certificate is changed.
"""

from itertools import permutations
import json
import time

import sympy as s
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_fixed_projection_kernel import PAIRS, reconstruct
from verify_cy_three_commutators_reduction import Y
from exact_multivariate_hilbert import hilbert
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify


def modular_pivots(rows, ncols, prime):
    data = [list(row) for row in rows]
    rank, columns = 0, []
    for col in range(ncols):
        chosen = next((j for j in range(rank, len(data))
                       if data[j][col] % prime), None)
        if chosen is None:
            continue
        data[rank], data[chosen] = data[chosen], data[rank]
        inverse = pow(data[rank][col] % prime, -1, prime)
        data[rank] = [co * inverse % prime for co in data[rank]]
        for row in range(len(data)):
            if row != rank:
                co = data[row][col]
                if co:
                    data[row] = [(a - co * b) % prime
                                 for a, b in zip(data[row], data[rank])]
        columns.append(col)
        rank += 1
        if rank == len(data):
            break
    return columns


def choose_pivot_embedding(K, D):
    """A deterministic finite-field embedding, used only to select minors."""
    def evaluate(co, prime, theta):
        out = 0
        for rational in co.to_list():
            out = (out * theta + int(rational.numerator)
                   * pow(int(rational.denominator) % prime, -1, prime)) % prime
        return out

    for prime in s.primerange(1009, 10000):
        roots = [s.sqrt_mod(value, prime) for value in (-1, 5, 7)]
        if any(root is None for root in roots):
            continue
        theta = sum(map(int, roots)) % prime
        modulus = 0
        for co in K.mod.to_list():
            modulus = (modulus * theta + int(co)) % prime
        assert modulus == 0
        try:
            square = evaluate(D, prime, theta)
            root = s.sqrt_mod(square, prime)
        except ValueError:
            continue
        if root is None or not square:
            continue

        def sample(co, p=prime, t=theta, r=int(root)):
            return (evaluate(co.a, p, t) + r * evaluate(co.b, p, t)) % p

        return int(prime), int(theta), int(root), sample
    raise RuntimeError("No pivot embedding in the bounded deterministic search")


def determinant3(rows, F):
    answer = F.zero
    for perm in permutations(range(3)):
        sign = (-1) ** sum(perm[a] > perm[b]
                           for a in range(3) for b in range(a + 1, 3))
        term = F(sign)
        for i in range(3):
            term *= rows[i][perm[i]]
        answer += term
    return answer


def successor(point, relations, F, sample, prime):
    """Compute and check ker(x -> x*point) using the ORIGINAL six relations."""
    matrix = [[sum((F(relations[4 * i + j][col]) * point[j]
                    for j in range(4)), F.zero)
               for col in range(6)] for i in range(4)]
    sampled = [[sample(co) for co in row] for row in matrix]
    columns = modular_pivots(sampled, 6, prime)
    assert len(columns) == 3
    transpose = [[matrix[i][col] for i in range(4)] for col in columns]
    cofactors = [(-1) ** j * determinant3(
        [[row[i] for i in range(4) if i != j] for row in transpose], F)
        for j in range(4)]
    first = next(j for j, co in enumerate(cofactors) if co)
    # Nonzero norm makes the chosen minor and normalization units at BOTH roots.
    assert cofactors[first].norm()
    target = [co / cofactors[first] for co in cofactors]
    assert target[first] == F.one
    assert all(not sum((target[i] * matrix[i][col] for i in range(4)), F.zero)
               for col in range(6))
    # A unit 3-minor and the normalized annihilator prove rank exactly three.
    return target, {"columns": columns, "minor_rows": [i for i in range(4)
                                                         if i != first]}


def main():
    started = time.monotonic()
    a, b, c, d = Y
    quadrics = [a * b, a * d, b * d - a * a,
               c * d, d * d - a * c, b * b + c * c]
    fixed = reconstruct(quadrics, bordered=False)
    assert fixed["constraint_rank"] == 54
    compact_rows = [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 12, 13]
    raw_kernel = fixed["kernel"]
    kernel = raw_kernel * raw_kernel[compact_rows, :].inv()
    assert kernel[compact_rows, :] == s.eye(12)
    print("SEED_FIXED_CYCLIC_KERNEL_PASS", flush=True)

    K = s.QQ.algebraic_field(s.I, s.sqrt(5), s.sqrt(7))
    assert s.expand(K.ext.as_expr() - (s.I + s.sqrt(5) + s.sqrt(7))) == 0
    assert list(map(int, K.mod.to_list())) == [1, 0, -44, 0, 542, 0, 964, 0, 841]
    h, k = s.sqrt(7), s.I * s.sqrt(5)
    f = h * (3 + 4 * k) / 178
    g = 3 * (-17 + 7 * k) / 178
    vector = s.Matrix([-6 * f, (29 + 9 * k) / 89, -12 * f,
                       (91 - 27 * k) / 89, (-20 + 3 * k) / 89,
                       -2 * f, -g, f, g, -2 * f, -6 * f, 1])
    coefficients = kernel * vector
    skew = s.zeros(12)
    for row, (i, j) in enumerate(PAIRS):
        skew[i, j], skew[j, i] = coefficients[row], -coefficients[row]
    C = DomainMatrix.from_Matrix(skew).convert_to(K)
    CSS = C.extract(range(6), range(6))
    determinant = CSS.det()
    assert determinant
    T = C.extract(range(12), range(6)) * CSS.inv()
    assert T.extract(range(6), range(6)).sub(DomainMatrix.eye(6, K)).is_zero_matrix
    assert C.sub(T * CSS * T.transpose()).is_zero_matrix
    frame = DomainMatrix.from_Matrix(fixed["frame"]).convert_to(K)
    relations = frame * T
    W = frame * C * frame.transpose()
    tensor = [co for row in W.to_list() for co in row]
    assert len(tensor) == 256
    outer = DomainMatrix([tensor[64 * i:64 * (i + 1)] for i in range(4)],
                         (4, 64), K)
    assert outer.rank() == 4 and W.rank() == 6
    print("SEED_ORIGINAL_SIX_RELATIONS_AND_TENSOR_PASS", flush=True)

    orthogonal = relations.transpose().nullspace().to_list()
    assert len(orthogonal) == 10
    dual = [[(i, j, row[4 * i + j]) for i in range(4) for j in range(4)
             if row[4 * i + j]] for row in orthogonal]
    dimensions, hilbert_report = hilbert(dual, K, 5)
    assert dimensions == [1, 4, 6, 4, 1, 0]
    print("SEED_ORIGINAL_QUADRATIC_DUAL_PASS", flush=True)

    h, k, ii = map(K.from_sympy, (s.sqrt(7), s.I * s.sqrt(5), s.I))
    D = (7 - 4 * h) * (5 + 2 * k) / 3
    b0 = (5 + k - h * (1 + k)) / 2
    c0 = (-41 + 20 * h + (4 - h) * k) / 12
    assert D and D == b0 * b0 - 4 * c0

    class BaseAdapter:
        zero, one = K.zero, K.one

        def __call__(self, value):
            if isinstance(value, type(K.one)):
                return value
            return K.convert(value)

    F = NativeQuadraticFunctionField(BaseAdapter(), D)
    z = (-F(b0) + F.generator) / 2
    assert z * z + F(b0) * z + F(c0) == F.zero
    rho = (h - 1) * (1 + k) / 6
    ell0, ell1 = (k - h) / 3, (h + 1) * (k - 1) / 6
    u_plus, u_minus = [F.zero, F.one, F(ii), F.zero], [F.zero, F.one, F(-ii), F.zero]
    psi = [[F.one, F(ell0) + F(ell1) * z, z, F(rho)]]
    prime, theta_mod, sqrtD_mod, sample = choose_pivot_embedding(K, D)
    raw_relations = relations.to_list()
    point_minors = []
    for j in range(4):
        target, minor = successor(psi[j], raw_relations, F, sample, prime)
        point_minors.append(minor)
        if j < 3:
            psi.append(target)
        else:
            assert target == psi[0]
        print("SEED_ORIGINAL_POINT_KERNEL_PASS", j, flush=True)

    points = [u_plus, u_minus] + psi
    spaces = {0: [], 1: [u_plus], 2: [u_minus],
              3: [u_plus, psi[0]], 4: [u_minus, psi[1]],
              5: [u_plus, psi[2]], 6: [u_minus, psi[3]],
              7: [u_plus, u_minus, psi[0]], 8: [u_plus, u_minus, psi[1]],
              9: [u_plus, psi[0], psi[3]], 10: [u_minus, psi[2], psi[3]],
              11: [[F(int(i == j)) for i in range(4)] for j in range(4)]}
    # IDs: L+, L-, P0, P1, P2, P3, H0, H1, H2, H3, m.
    table = {1: (0, 0, 1), 2: (0, 1, 2), 3: (1, 2, 4),
             4: (2, 3, 5), 5: (1, 4, 6), 6: (2, 5, 3),
             7: (3, 1, 10), 10: (6, 4, 8), 8: (4, 0, 9),
             9: (3, 5, 7), 11: (7, 3, 11)}

    def unit(norm):
        assert norm  # Exact nonzero element of the number field K.

    filtration = certify(tensor, F, sample, prime, spaces, points, table, 11,
                         unit_callback=unit)
    norms = filtration.pop("pivot_norms")
    filtration["exact_unit_norm_count"] = len(norms)
    wedge_coefficients = T.extract(range(6, 12), range(6)).to_Matrix()
    report = {
        "status": "PASS",
        "scope": "One explicit independent AS4 seed; no full candidate classification",
        "source_math_revision": 475,
        "source_equations": ["QBZ1", "QBK1", "QBK2", "QBK3", "QBK4"],
        "seed_constants": "k=i*sqrt(5), omega=1, f=sqrt(7)*(3+4*k)/178",
        "relation_convention": "r_j=sym(q_j)+i*sum_l B[l,j]*(x_l y_l-y_l x_l)",
        "symmetric_projection": list(map(str, quadrics)),
        "wedge_order": ["ab-ba", "ac-ca", "ad-da", "bc-cb", "bd-db", "cd-dc"],
        "B": [[str(s.expand(co)) for co in row] for row in wedge_coefficients.tolist()],
        "original_dual_dimensions": dimensions,
        "hilbert_elimination": hilbert_report,
        "tensor_flattening_ranks": [4, 6, 4, 1],
        "original_point_kernel_minors": point_minors,
        "filtration": filtration,
        "finite_field_for_minor_selection_only": [prime, theta_mod, sqrtD_mod],
        "argument": "Original quadratic dual equals finite apolar Frobenius algebra by dimensions 0..5 and cyclic contraction ranks. Exact eleven-ideal Koszul filtration over finite etale S descends by flat Tor base change. Koszul Frobenius duality gives AS4 and H_A=(1-t)^(-4).",
        "excluded_dependencies": ["candidate cover", "Pfaffian membership witnesses", "F regularity", "external assets"],
        "elapsed_seconds": time.monotonic() - started,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
