#!/usr/bin/env python3
"""Exact certificate for the nineteen-dimensional matching-axes component.

The all-parameter Koszul AS-regularity input is the proof in
research/proofs/SCALAR_MINUS_ZERO_FOUR_MATCHING_AXES.tex.  The finite
computations here do not prove AS regularity, Koszulness, or exhaustion.
They check the full symbolic Gram rank-six presentation, a rational smooth
source chart, fixed QQ tangent minors at an actual W_a point, and the
identification of all 256 top coefficients at that point.  Component and
uniqueness conclusions use the accompanying geometric argument in TeX.

Dependencies: Python 3, SymPy, moduli_tangent.py, sem22_relations.py,
verify_moduli_sem22_residual.py.  The fixed certificate is read only;
normal execution never creates or overwrites certificates.
"""
from itertools import product
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import build_tangent_data
from verify_moduli_sem22_residual import source as residual_source
from verify_moduli_sem22_residual import top_invariants


HERE = Path(__file__).resolve().parent
COLUMNS = (0, 2, 3, 5, 7, 9)  # aa, ac, ad, bb, bd, cb
ROWS = (0, 8, 3, 5, 13, 12)  # aa, ca, ad, bb, db, da


def zero(matrix):
    return all(sp.cancel(entry) == 0 for entry in matrix)


def rational_rank(matrix):
    return len(DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rref()[1])


def matching_gram(P, Q, m, n, u, t):
    """The full 16-by-16 cyclic Gram matrix in lexicographic (a,b,c,d) words."""
    P, Q, m, n, u, t = map(sp.sympify, (P, Q, m, n, u, t))
    A, B = P**2-m**2, Q**2-n**2
    D, E = P+4*Q/(B*(1+t)), Q+4*P/(A*(1+t))
    block = sp.Matrix([
        [P, 0, m, m, 0, 0], [0, Q, 0, 0, n, n],
        [m, 0, D, P, -2, 0], [m, 0, P, D, 0, 2],
        [0, n, -2, 0, E, Q], [0, n, 0, 2, Q, E],
    ])
    gram = sp.diag(block, sp.Matrix([[u, 2], [2, 4/u]]),
                   sp.Matrix([[u, -2], [-2, 4/u]]))
    # aa=cc, bb=dd; ab=ba=cd=dc=0 in the apolar dual.
    reduction = sp.zeros(10, 16)
    words = ((0, 10), (5, 15), (2,), (8,), (7,), (13,),
             (3,), (6,), (12,), (9,))
    for row, indices in enumerate(words):
        for index in indices:
            reduction[row, index] = 1
    return reduction.T*gram*reduction


def symbolic_source_checks():
    P, Q, m, n, u, t = sp.symbols("P Q m n u t")
    A, B = P**2-m**2, Q**2-n**2
    equation = (t**2-1)*A*B-4*P*Q
    gram = matching_gram(P, Q, m, n, u, t)
    relation = gram[:, COLUMNS]
    minor = gram.extract(ROWS, COLUMNS)
    assert sp.cancel(minor.det()+2*u*A*B) == 0
    residual = gram-relation*minor.inv()*gram[list(ROWS), :]
    field = sp.QQ.frac_field(P, Q, m, n, u)
    equation_polynomial = sp.Poly(equation, t, domain=field)
    def zero_on_source(entry):
        numerator = sp.fraction(sp.cancel(entry))[0]
        assert sp.Poly(numerator, t, domain=field).rem(
            equation_polynomial).is_zero
    for entry in residual:
        zero_on_source(entry)
    for a, b, c, d in product(range(4), repeat=4):
        assert sp.cancel(gram[4*a+b, 4*c+d]-gram[4*d+a, 4*b+c]) == 0
    odd = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*gram[4*b+i, 4*j+k]
        for i, j, k in product(range(4), repeat=3))/6)
    assert zero(odd-sp.Rational(2, 3)*sp.diag(1, 1, -1, -1))
    symmetric_words = ((0, 0), (0, 2), (0, 3), (1, 1), (1, 3), (1, 2))
    symmetric_minor = sp.Matrix.vstack(*[
        relation[4*a+b, :] + (relation[4*b+a, :] if a != b else sp.zeros(1, 6))
        for a, b in symmetric_words
    ])
    alternating_words = ((0, 2), (0, 3), (1, 3), (1, 2))
    alternating_minor = sp.Matrix.vstack(*[
        relation[4*a+b, [1, 2, 4, 5]]-relation[4*b+a, [1, 2, 4, 5]]
        for a, b in alternating_words
    ])
    zero_on_source(symmetric_minor.det(method="domain-ge")-16*A*B*(t+1))
    zero_on_source(alternating_minor.det(method="domain-ge")-64/(t+1))
    for a, b in product(range(4), repeat=2):
        assert zero(relation[4*a+b, [0, 3]]-relation[4*b+a, [0, 3]])
    alpha, beta, p, tau, v = sp.symbols("alpha beta p tau v")
    q = 4/((tau**2-1)*(1-alpha**2)*(1-beta**2)*p)
    chart = {P: p, Q: q, m: alpha*p, n: beta*q, u: v, t: tau}
    assert sp.cancel(equation.subs(chart, simultaneous=True)) == 0
    print("PASS: all-coefficient cyclic Gram, fixed rank-six minor, "
          "Schur identity modulo the source equation, pure dimensions (0,2), "
          "and rational chart")
    return (alpha, beta, p, tau, v), matching_gram(
        p, q, alpha*p, beta*q, v, tau)


def reconstructed_top(data):
    """Recover K4 from actual quadratic syzygies, without a cyclic ansatz."""
    words3 = tuple(product(range(4), repeat=3))
    degree3 = data["mu"][:, :24]*data["syzygies"][:24, :]
    assert rational_rank(degree3) == 4
    left, right = sp.zeros(256, 16), sp.zeros(256, 16)
    for a, j in product(range(4), repeat=2):
        for row, word in enumerate(words3):
            b, c, d = word
            left[64*a+16*b+4*c+d, 4*a+j] = degree3[row, j]
            right[64*b+16*c+4*d+a, 4*j+a] = degree3[row, j]
    kernel = DomainMatrix.from_Matrix(left.row_join(-right)).convert_to(
        sp.QQ).nullspace().to_Matrix().T
    assert kernel.cols == 1
    top = left*kernel[:16, :]
    top /= next(entry for entry in top if entry != 0)
    return top


def fixed_checks(coordinates, gram, certificate):
    assert certificate["coefficient_field"] == "QQ"
    assert certificate["source_coordinates"] == ["alpha", "beta", "P", "t", "u"]
    assert certificate["relation_columns_zero_based"] == list(COLUMNS)
    point = dict(zip(coordinates, map(sp.Rational, certificate["source_point"])))
    assert tuple(point[z] for z in coordinates) == (
        3, 3, sp.Rational(21, 16), sp.Rational(5, 3), -2)
    relation = gram[:, COLUMNS]
    data = build_tangent_data(relation.subs(point),
                             [relation.diff(z).subs(point) for z in coordinates])
    assert ["".join(map(str, w)) for w in data["normal2_words"]] == certificate["quotient2_words"]
    assert ["".join(map(str, w)) for w in data["normal3_words"]] == certificate["quotient3_words"]
    assert zero(data["theta"]*data["orbit"])
    assert zero(data["theta"]*data["parameters"])
    matrices = {name: data[name] for name in ("mu", "theta", "orbit", "parameters")}
    matrices["saturated"] = data["orbit"].row_join(data["parameters"])
    expected = {"mu": 44, "theta": 41, "orbit": 15,
                "parameters": 5, "saturated": 19}
    residues = {}
    for name, matrix in matrices.items():
        fixed = certificate["minors"][name]
        minor = matrix.extract(fixed["rows_zero_based"], fixed["columns_zero_based"])
        determinant = minor.det(method="domain-ge")
        assert determinant == sp.Rational(fixed["determinant"]) != 0
        assert rational_rank(matrix) == fixed["rank"] == expected[name]
        residues[name] = int(determinant.p)*pow(int(determinant.q), -1, 65537) % 65537
        assert residues[name] == fixed["determinant_mod_65537"]
    actual = reconstructed_top(data)
    target = sp.Matrix(256, 1, list(gram.subs(point)))
    target /= next(entry for entry in target if entry != 0)
    assert actual == target
    nu, odd = top_invariants(data)
    assert nu == -sp.eye(4)
    assert odd == sp.Rational(32, 63)*sp.diag(1, 1, -1, -1)
    print(f"PASS: fixed QQ ranks {expected}, Theta*O=Theta*P=0; "
          f"minor residues {residues}; true nu=-I and odd (2,2)")
    return gram.subs(point)


def residual_identification(target_gram, certificate):
    residual_point = list(map(sp.Rational, certificate["residual_source_point"]))
    assert residual_point == [3, 1, 2, 7]
    relation = residual_source(*residual_point, 1)[2]
    top = reconstructed_top(build_tangent_data(relation))
    permutation = certificate["dual_basis_permutation"]
    assert permutation == [0, 1, 3, 2]  # (a,b,c,d)=(x,y,q,p)
    transformed = sp.Matrix(16, 16, lambda i, j: top[
        64*permutation[i//4]+16*permutation[i % 4]
        +4*permutation[j//4]+permutation[j % 4]])
    scale = sp.Rational(certificate["top_scale"])
    assert scale == sp.Rational(21, 16)
    assert scale*transformed == target_gram
    permutation_matrix = sp.zeros(4)
    for old, new in enumerate(permutation):
        permutation_matrix[old, new] = 1
    transported = sp.kronecker_product(permutation_matrix.T,
                                      permutation_matrix.T)*relation
    target_relation = target_gram[:, COLUMNS]
    assert rational_rank(transported.row_join(target_relation)) == 6
    print("PASS: W_a(3,1,2,7) matches all 256 Gram coefficients and the "
          "six-dimensional relation space at the certified smooth point")


def residual_slice_identification():
    """Identify the entire Q=1 residual slice, with symbolic coefficients."""
    r, xi, C = sp.symbols("r xi C", nonzero=True)
    lam, w = (xi-1/xi)/2, (xi+1/xi)/2
    P = -2*C*lam/(1-r**2)
    Q = -2*lam/(C*(1-r**2))
    m, n, u, t = r*P, r*Q, -sp.Integer(2), w/lam
    assert sp.cancel((t**2-1)*(P**2-m**2)*(Q**2-n**2)-4*P*Q) == 0
    assert sp.cancel(t+1-xi/lam) == 0
    target = matching_gram(P, Q, m, n, u, t)[:, COLUMNS].applyfunc(sp.cancel)
    relation = residual_source(r, sp.Integer(1), xi, C, 1)[2]
    permutation = sp.zeros(4)
    for j, i in enumerate((0, 1, 3, 2)):
        permutation[i, j] = 1
    transported = sp.kronecker_product(permutation, permutation)*relation
    pivots = [0, 2, 3, 5, 7, 9]
    target_chart = target*target[pivots, :].inv()
    source_chart = transported*transported[pivots, :].inv()
    assert zero(target_chart-source_chart)
    print("PASS: full symbolic Q=1 residual slice has alpha=beta=r, u=-2 "
          "inside the matching-axes source; all 96 relation coefficients agree")


def main():
    filename = HERE.parent/"research"/"moduli"/"matching_axes_component_certificate.json"
    certificate = json.loads(filename.read_text())
    coordinates, gram = symbolic_source_checks()
    target = fixed_checks(coordinates, gram, certificate)
    residual_identification(target, certificate)
    residual_slice_identification()
    print("PASS: matching-axes component certificate; the all-degree AS "
          "input and geometric component argument remain the cited TeX proofs")


if __name__ == "__main__":
    main()
