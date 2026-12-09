#!/usr/bin/env python3
"""Exact certificate for the residual (xy)(pq) semisimple (2,2) twist.

Dependencies: SymPy, moduli_tangent.py, sem22_relations.py.
Checks fixed QQ minors for both signs, global projection minors, and the
actual degree-four Koszul intersection at the specified point.
AS regularity comes from the source theorem and ordinary twisting, not
from finite-degree calculations. No ambient component is inferred here.
"""
from itertools import product
from pathlib import Path
import json
import sys
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
for directory in (HERE, HERE.parent / "as4" / "code",
                  HERE.parent / "sem22_images"):
    if directory.is_dir():
        sys.path.insert(0, str(directory))
from moduli_tangent import build_tangent_data
from sem22_relations import first_table, right_twist


def zero(matrix):
    return all(sp.cancel(entry) == 0 for entry in matrix)


def rational_rank(matrix):
    return len(DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rref()[1])


def source(r, q, xi, C, epsilon):
    lam, w = (xi-1/xi)/2, (xi+1/xi)/2
    relation = first_table(r*q, r, lam, w*q, w/q, C)
    H = sp.zeros(4)
    for j, scale in enumerate((1, epsilon*C*q, epsilon*C, q)):
        H[(1, 0, 3, 2)[j], j] = scale
    return relation, H, right_twist(relation, H)


def projection_checks(twisted, H, q, xi, C, epsilon):
    assert zero(H**2-epsilon*C*q*sp.eye(4))
    assert sp.cancel(H.det()-C**2*q**2) == 0
    assert zero(H**4-H.det()*sp.eye(4))
    symmetric_words = ((0, 0), (1, 1), (0, 2), (1, 3), (0, 3), (1, 2))
    symmetric_minor = sp.Matrix.vstack(*[
        twisted[4*i+j, :] + (twisted[4*j+i, :] if i != j else sp.zeros(1, 6))
        for i, j in symmetric_words
    ])
    alternating_words = ((0, 2), (1, 3), (0, 3), (1, 2))
    alternating_minor = sp.Matrix.vstack(*[
        twisted[4*i+j, 2:6]-twisted[4*j+i, 2:6]
        for i, j in alternating_words
    ])
    assert sp.cancel(symmetric_minor.det()+8*xi/(C**4*q**3)) == 0
    assert sp.cancel(alternating_minor.det()+8*epsilon/(C**3*q**2*xi)) == 0
    for i, j in product(range(4), repeat=2):
        assert zero(twisted[4*i+j, :2]-twisted[4*j+i, :2])


def sign_and_pencil_checks(r, q, xi, C, epsilon, twisted):
    G = sp.zeros(4)
    for j in range(4):
        G[3-j, j] = 1
    target = source(r*q, 1/q, xi, C, -epsilon)[2]
    lam, w = (xi-1/xi)/2, (xi+1/xi)/2
    column = sp.diag(1/q, -1/q, 1, 1, 1, 1)
    column[2:4, 2:4] = sp.Matrix([[0, -1/q], [-1/q, 0]])
    column[4:6, 4:6] = sp.Matrix([[-w/q**2, lam/q], [-lam/q, w]])
    assert zero(sp.kronecker_product(G, G)*twisted-target*column)
    assert sp.cancel(column.det()+q**(-6)) == 0
    A, B = sp.zeros(4), sp.zeros(4)
    A[0, 0], A[3, 3], A[0, 3], A[3, 0] = 1, 1/q, r, r
    B[1, 1], B[2, 2], B[1, 2], B[2, 1] = 1, q, r*q, r*q
    assert zero(twisted[:, 0]-sp.Matrix(16, 1, A))
    assert zero(twisted[:, 1]-epsilon/(C*q)*sp.Matrix(16, 1, B))
    a, b = sp.symbols("a b")
    assert sp.factor((a*A+b*B).det()) == a**2*b**2*(q*r**2-1)**2
    # At the stated S_infinity point, no two diagonal coefficients vanish
    # simultaneously for a nonzero member of the symmetric pencil.
    linear_forms = [(-1, 0), (1, 1), (1, sp.Rational(5, 26)),
                    (1, -sp.Rational(99, 26))]
    for i in range(4):
        for j in range(i):
            assert sp.Matrix([linear_forms[i], linear_forms[j]]).det() != 0


def top_invariants(data):
    """Reconstruct K4 from K3=(V R) intersect (R V), with no cyclic ansatz."""
    words3 = list(product(range(4), repeat=3))
    words4 = list(product(range(4), repeat=4))
    index4 = {word: index for index, word in enumerate(words4)}
    W3 = data["mu"][:, :24]*data["syzygies"][:24, :]
    assert rational_rank(W3) == 4
    left, right = sp.zeros(256, 16), sp.zeros(256, 16)
    for a, j in product(range(4), repeat=2):
        for index, word in enumerate(words3):
            left[index4[(a,)+word], 4*a+j] = W3[index, j]
            right[index4[word+(a,)], 4*j+a] = W3[index, j]
    kernel = DomainMatrix.from_Matrix(left.row_join(-right)).convert_to(
        sp.QQ).nullspace().to_Matrix().T
    assert kernel.cols == 1
    top = left*kernel[:16, :]
    top /= next(entry for entry in top if entry != 0)
    front = sp.Matrix(4, 64, list(top))
    rotated = sp.Matrix(4, 64, lambda a, j: top[index4[words3[j]+(a,)]])
    pivot_columns = list(DomainMatrix.from_Matrix(rotated).convert_to(
        sp.QQ).rref()[1])
    assert len(pivot_columns) == 4
    nu = -front[:, pivot_columns]*rotated[:, pivot_columns].inv()
    assert zero(nu*rotated+front)
    N = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*top[index4[b, i, j, k]]
        for i, j, k in product(range(4), repeat=3))/6)
    return nu, N


def main():
    filename = "sem22_residual_certificate.json"
    paths = (HERE.parent / "research" / "moduli" / filename, HERE / filename)
    certificate = json.loads(next(path for path in paths if path.is_file()).read_text())
    assert certificate["coefficient_field"] == "QQ"
    assert certificate["source_coordinates"] == ["r", "q", "xi", "C"]
    r, q, xi, C = sp.symbols("r q xi C", nonzero=True)
    coordinates = (r, q, xi, C)
    point = dict(zip(coordinates, map(sp.Rational, certificate["source_point"])))
    assert point == {r: 3, q: 2, xi: 2, C: 7}
    assert (q*C*xi*(xi**2-1)*(1-r**2*q)).subs(point) != 0
    for epsilon in (1, -1):
        relation, H, twisted = source(r, q, xi, C, epsilon)
        projection_checks(twisted, H, q, xi, C, epsilon)
        sign_and_pencil_checks(r, q, xi, C, epsilon, twisted)
        derivatives = [twisted.diff(z).subs(point) for z in coordinates]
        data = build_tangent_data(twisted.subs(point), derivatives)
        assert ["".join(map(str, word)) for word in data["normal2_words"]] == certificate["quotient2_words"]
        assert ["".join(map(str, word)) for word in data["normal3_words"]] == certificate["quotient3_words"]
        assert zero(data["theta"]*data["orbit"])
        assert zero(data["theta"]*data["parameters"])
        matrices = {name: data[name] for name in ("mu", "theta", "orbit", "parameters")}
        matrices["saturated"] = data["orbit"].row_join(data["parameters"])
        branch = certificate["branches"][str(epsilon)]
        ranks = {}
        for name, matrix in matrices.items():
            fixed = certificate["minors"][name]
            minor = matrix.extract(fixed["rows_zero_based"], fixed["columns_zero_based"])
            determinant = minor.det(method="domain-ge")
            assert determinant == sp.Rational(branch["determinants"][name]) != 0
            ranks[name] = rational_rank(matrix)
            assert ranks[name] == fixed["rank"]
        nu, N = top_invariants(data)
        assert zero(nu+sp.eye(4))
        expected_diagonal = [sp.sympify(x) for x in branch["odd_operator_diagonal"]]
        assert N == sp.diag(*expected_diagonal)
        assert zero(N**2-sp.Rational(34, 63)**2*sp.eye(4))
        assert N.trace() == 0
        assert 3*(N**3).trace()**2-(N**2).trace()**3 != 0
        print(f"PASS epsilon={epsilon}: global projection minors, "
              f"QQ ranks {ranks}, true nu=-I, odd N semisimple (2,2)")
    print("PASS: both signs have the same image, rank-two symmetric pencils "
          "separate it from S_infinity; the component-count conclusion "
          "uses the complete comparison proof in TeX.")


if __name__ == "__main__":
    main()

