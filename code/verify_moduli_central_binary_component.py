#!/usr/bin/env python3
"""Fixed exact certificate for the central-binary second component.

The all-parameter Koszul AS input is the proof
research/proofs/SCALAR_MINUS_ZERO_FOUR_CENTRAL_BINARY.tex.  This verifier
does not infer AS regularity from finitely many Hilbert coefficients.
It checks the full symbolic source, the fixed QQ ranks (44,42,15,3,17),
and a nonzero quadratic Schur equation on an extra tangent direction.
The formal local-dimension argument is in the accompanying TeX proof.

The JSON certificate is read only; execution never regenerates it.
Dependencies: Python 3, SymPy, moduli_tangent.py and the top helpers in
verify_moduli_sem22_residual.py / sem22_relations.py.
"""
from itertools import product
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import build_tangent_data, relation_matrix
from verify_moduli_sem22_residual import top_invariants


HERE = Path(__file__).resolve().parent
GRAM_COLUMNS = (1, 11, 2, 3, 6, 7)
IDENTITY_ROWS = (11, 1, 13, 9, 12, 8)


def zero(matrix):
    return all(sp.cancel(entry) == 0 for entry in matrix)


def rational_rank(matrix):
    return len(DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rref()[1])


def central_relation(xi, f, g):
    xi, f, g = map(sp.sympify, (xi, f, g))
    r, lam = (xi+1/xi)/2, (xi-1/xi)/2
    return relation_matrix([
        {(2, 3): 1, (3, 2): 1},
        {(0, 1): 1, (1, 0): 1, (2, 2): f, (3, 3): g},
        {(0, 2): r, (1, 3): lam, (3, 1): 1},
        {(0, 3): -r, (1, 2): -lam, (2, 1): 1},
        {(1, 2): -r, (0, 3): -lam, (3, 0): 1},
        {(1, 3): r, (0, 2): lam, (2, 0): 1},
    ])


def central_gram(xi, f, g):
    """Original cyclic Gram with L=r Q tensor Q and F=diag(f,g)."""
    xi, f, g = map(sp.sympify, (xi, f, g))
    r, lam = (xi+1/xi)/2, (xi-1/xi)/2
    Q = sp.Matrix([[0, 1], [1, 0]])
    e = sp.Matrix([[0, 1], [-1, 0]])
    J = sp.kronecker_product(e, e)
    K = J*(r*sp.kronecker_product(Q, Q))+lam*J
    F = sp.diag(f, g)
    coefficients = {}

    def put(word, value):
        for _ in range(4):
            if word in coefficients:
                assert sp.cancel(coefficients[word]-value) == 0
            coefficients[word] = value
            word = word[-1:]+word[:-1]

    for i, j, a, b in product(range(2), repeat=4):
        put((i, j, 2+a, 2+b), Q[i, j]*Q[a, b])
        put((i, 2+a, j, 2+b), K[2*i+a, 2*j+b])
        put((2+i, 2+j, 2+a, 2+b), Q[i, j]*F[a, b]+F[i, j]*Q[a, b])
    return sp.Matrix(16, 16, lambda i, j: coefficients.get(
        (i//4, i % 4, j//4, j % 4), 0))


def symbolic_checks():
    xi, f, g = sp.symbols("xi f g")
    relation = central_relation(xi, f, g)
    gram = central_gram(xi, f, g)
    assert relation[list(IDENTITY_ROWS), :] == sp.eye(6)
    assert zero(relation-gram[:, GRAM_COLUMNS])
    assert zero(gram-relation*gram[list(IDENTITY_ROWS), :])
    for a, b, c, d in product(range(4), repeat=4):
        assert sp.cancel(gram[4*a+b, 4*c+d]-gram[4*d+a, 4*b+c]) == 0
    lam = (xi-1/xi)/2
    odd = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*gram[4*b+i, 4*j+k]
        for i, j, k in product(range(4), repeat=3))/6)
    assert zero(odd-lam*sp.diag(-1, -1, 1, 1)/3)
    sym_rows = ((0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2))
    sym = sp.Matrix.vstack(*(relation[4*a+b, :]+relation[4*b+a, :]
                            for a, b in sym_rows))
    alt_rows = ((0, 2), (1, 3), (0, 3), (1, 2))
    alt = sp.Matrix.vstack(*(relation[4*a+b, :]-relation[4*b+a, :]
                            for a, b in alt_rows))
    assert sp.cancel(sym.det()/lam**2) == 16
    assert alt[:, :2] == sp.zeros(4, 2)
    assert sp.cancel(alt[:, (2, 5, 3, 4)].det()/lam**2) == -4
    print("PASS: full cyclic Gram source, global identity minor, odd (2,2), "
          "pure alternating dimension 0 and pure symmetric dimension 2")
    return (xi, f, g), relation, gram


def literature_comparison(coordinates, relation):
    """BILN arXiv:2511.08390v1 Table 6, O, with its two square tails.

    This is an explicit comparison, not an extra AS-regularity input.
    The trimmed known O family is obtained only when f=g=0.
    """
    xi, f, g = coordinates
    r, lam = (xi+1/xi)/2, (xi-1/xi)/2
    f_lit = r**2/lam**2
    # Literature generators (w,x,y,z)=(c,i*lambda*d/r,a,i*b).
    basis = sp.eye(4)
    change = sp.Matrix.hstack(basis[:, 2], sp.I*lam/r*basis[:, 3],
                             basis[:, 0], sp.I*basis[:, 1])
    O = relation_matrix([
        {(1, 0): 1, (0, 1): 1},
        {(3, 2): 1, (2, 3): 1, (0, 0): sp.I*f,
         (1, 1): -sp.I*g*f_lit},
        {(2, 0): 1, (0, 2): -lam, (1, 3): -lam*f_lit},
        {(2, 1): 1, (1, 2): lam, (0, 3): -lam},
        {(3, 0): 1, (1, 2): -lam*f_lit, (0, 3): lam},
        {(3, 1): 1, (0, 2): -lam, (1, 3): -lam},
    ])
    transformed = sp.kronecker_product(change, change)*O
    column_change = transformed[list(IDENTITY_ROWS), :]
    assert zero(transformed-relation*column_change)
    assert sp.cancel(column_change.det()+(lam/r)**3) == 0
    assert sp.cancel(lam**2*(f_lit-1)-1) == 0
    print("PASS: known trimmed double extension O at f=g=0, "
          "and full two-square-tail identity in all 96 coefficients")


def mu_matrix(relation):
    return sp.kronecker_product(sp.eye(4), relation).row_join(
        sp.kronecker_product(relation, sp.eye(4)))


def vectorize(matrix):
    return sp.Matrix(list(matrix.T))


def tangent_lift(vector, free2):
    answer = sp.zeros(16, 6)
    for j in range(6):
        for i, word in enumerate(free2):
            answer[4*word[0]+word[1], j] = vector[10*j+i]
    return answer


def fixed_checks(coordinates, relation, gram, certificate):
    assert certificate["coefficient_field"] == "QQ"
    assert certificate["source_coordinates"] == ["xi", "f", "g"]
    values = tuple(map(sp.Rational, certificate["source_point"]))
    assert values == (2, 2, 3)
    point = dict(zip(coordinates, values))
    R0 = relation.subs(point)
    data = build_tangent_data(R0, [relation.diff(z).subs(point) for z in coordinates])
    assert data["mu"] == mu_matrix(R0)
    assert ["".join(map(str, w)) for w in data["normal2_words"]] == certificate["quotient2_words"]
    assert ["".join(map(str, w)) for w in data["normal3_words"]] == certificate["quotient3_words"]
    assert zero(data["theta"]*data["orbit"])
    assert zero(data["theta"]*data["parameters"])
    matrices = {name: data[name] for name in ("mu", "theta", "orbit", "parameters")}
    matrices["saturated"] = data["orbit"].row_join(data["parameters"])
    expected = {"mu": 44, "theta": 42, "orbit": 15, "parameters": 3, "saturated": 17}
    for name, matrix in matrices.items():
        fixed = certificate["minors"][name]
        determinant = matrix.extract(fixed["rows_zero_based"], fixed["columns_zero_based"]).det(method="domain-ge")
        assert determinant == sp.Rational(fixed["determinant"]) != 0
        assert rational_rank(matrix) == fixed["rank"] == expected[name]
    nu, odd = top_invariants(data)
    assert nu == -sp.eye(4)
    assert odd == sp.diag(-1, -1, 1, 1)/4
    print(f"PASS: fixed QQ ranks {expected}; actual nu=-I and odd (2,2)")
    return data


def quadratic_checks(data, certificate):
    fixed = certificate["quadratic_witness"]
    D = sp.zeros(16, 6)
    for row, column, value in fixed["relation_derivative_sparse"]:
        D[row, column] = sp.Rational(value)
    assert fixed["relation_derivative_sparse"] == [
        [0, 0, "25"], [4, 1, "-75"], [5, 0, "-25"], [8, 2, "89"],
        [9, 3, "15"], [9, 4, "9"], [12, 3, "80"], [13, 2, "-15"],
    ]
    tangent = vectorize(data["quotient2"]*D)
    assert tangent_lift(tangent, data["normal2_words"]) == D
    assert data["theta"]*tangent == sp.zeros(80, 1)
    assert rational_rank(data["orbit"].row_join(data["parameters"]).row_join(tangent)) == 18

    M = data["mu"]
    rows = certificate["minors"]["mu"]["rows_zero_based"]
    columns = certificate["minors"]["mu"]["columns_zero_based"]
    free_rows = [i for i in range(64) if i not in rows]
    free_columns = [i for i in range(48) if i not in columns]
    A, B = M.extract(rows, columns), M.extract(rows, free_columns)
    C, E = M.extract(free_rows, columns), M.extract(free_rows, free_columns)
    inverse = A.inv()
    assert E-C*inverse*B == sp.zeros(20, 4)
    dM = mu_matrix(D)
    a, b = dM.extract(rows, columns), dM.extract(rows, free_columns)
    c, e = dM.extract(free_rows, columns), dM.extract(free_rows, free_columns)
    linear = e-c*inverse*B-C*inverse*b+C*inverse*a*inverse*B
    assert linear == sp.zeros(20, 4)
    quadratic = (-c*inverse*b+c*inverse*a*inverse*B
                 +C*inverse*a*inverse*b-C*inverse*a*inverse*a*inverse*B)
    # Direct Schur Jacobian in all sixty Grassmann coordinates.
    def linear_schur(delta):
        A1, B1 = delta.extract(rows, columns), delta.extract(rows, free_columns)
        C1, E1 = delta.extract(free_rows, columns), delta.extract(free_rows, free_columns)
        return E1-C1*inverse*B-C*inverse*B1+C*inverse*A1*inverse*B
    jacobian = sp.Matrix.hstack(*(vectorize(linear_schur(mu_matrix(
        tangent_lift(sp.eye(60)[:, j], data["normal2_words"])))) for j in range(60)))
    assert jacobian == data["theta"]
    assert fixed["schur_original_row"] == 16
    assert fixed["schur_original_column"] == 46
    row, column = free_rows.index(16), free_columns.index(46)
    index = 20*column+row
    assert index == fixed["schur_vector_index"] == 41
    assert jacobian[index, :] == sp.zeros(1, 60)
    value = quadratic[row, column]
    assert value == sp.Rational(fixed["quadratic_schur_coefficient"]) == -4500
    assert A.det(method="domain-ge")*value == sp.Rational(
        fixed["quadratic_45_minor_coefficient"]) == sp.Rational(16875, 4)
    print("PASS: extra tangent D; Schur row 41 has zero full linear part "
          "and quadratic coefficient -4500; the fixed 45-minor coefficient is 16875/4")


def main():
    path = HERE.parent/"research"/"moduli"/"central_binary_component_certificate.json"
    certificate = json.loads(path.read_text())
    coordinates, relation, gram = symbolic_checks()
    literature_comparison(coordinates, relation)
    data = fixed_checks(coordinates, relation, gram, certificate)
    quadratic_checks(data, certificate)
    print("PASS: central-binary second-component certificate; AS input, "
          "formal dimension bound, component separation and boundary coverage are in TeX")


if __name__ == "__main__":
    main()
