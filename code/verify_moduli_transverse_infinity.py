#!/usr/bin/env python3
"""Exact transverse-binary Gram source and S_infinity image certificate.

The entire rational five-parameter source gives rank-six cyclic Gram
matrices with four independent first contractions, hence points of the
necessary degree-three scheme X3.  This is not an all-parameter AS
sufficiency test.  The TeX proof uses the existing smooth S_infinity AS
point, irreducibility of this source, a rank-17 saturated differential,
and the dense constructible image of the known AS S_infinity family.
It concludes equality of candidate image closures and density of AS
points, not AS regularity at every candidate parameter.

Requires Python 3, SymPy, moduli_tangent.py, and the top-reconstruction
helpers in verify_moduli_matching_axes_component.py.  The fixed JSON
certificate is read only; normal execution never overwrites it.
"""
from itertools import product
from pathlib import Path
import json
import sympy as sp
from moduli_tangent import build_tangent_data, relation_matrix
from verify_moduli_matching_axes_component import (
    reconstructed_top, rational_rank, zero,
)


HERE = Path(__file__).resolve().parent
COLUMNS = (0, 5, 2, 3, 6, 7)  # xx, yy, xz, xw, yz, yw
ROWS = (0, 5, 8, 12, 9, 13)  # xx, yy, zx, wx, zy, wy


def transverse_gram(a, b, kappa, t1, t2):
    """All coefficients in the normalized nonzero-odd-volume chart."""
    a, b, kappa, t1, t2 = map(sp.sympify, (a, b, kappa, t1, t2))
    d, c = 1/(a*(t1**2-1)), 1/(b*(t2**2-1))
    delta = a*d-b*c
    P, Q = kappa*a*b, -kappa*c*d
    Z, W = delta/(kappa*b*d), -delta/(kappa*a*c)
    epsilon = sp.Matrix([[0, 1], [-1, 0]])
    J = sp.kronecker_product(epsilon, epsilon)
    C = sp.diag(a, b, c, d)
    K = sp.diag(t1*a, t2*b, t2*c, t1*d)+J
    coefficients = {}

    def put(word, value):
        for _ in range(4):
            if word in coefficients:
                assert sp.cancel(coefficients[word]-value) == 0
            coefficients[word] = value
            word = word[-1:]+word[:-1]

    for i, value in enumerate((P, Q, Z, W)):
        put((i,)*4, value)
    for i, k, j, ell in product(range(2), repeat=4):
        put((i, k, j+2, ell+2), C[2*i+j, 2*k+ell])
        put((i, j+2, k, ell+2), K[2*i+j, 2*k+ell])
    return sp.Matrix(16, 16, lambda i, j: coefficients.get(
        (i//4, i % 4, j//4, j % 4), 0))


def infinity_relation(A, B):
    """The six published S_infinity relations, in the manuscript convention."""
    A, B = map(sp.sympify, (A, B))
    C = -(A+B)/(1+A*B)
    return relation_matrix([
        {(0, 1): 1, (1, 0): -1, (2, 3): -A, (3, 2): -A},
        {(0, 1): 1, (1, 0): 1, (2, 3): -1, (3, 2): 1},
        {(0, 2): 1, (2, 0): -1, (3, 1): -B, (1, 3): -B},
        {(0, 2): 1, (2, 0): 1, (3, 1): -1, (1, 3): 1},
        {(0, 0): -1, (1, 1): 1, (2, 2): 1, (3, 3): 1},
        {(1, 1): 1, (2, 2): (1+A)/(1-B), (3, 3): (1-A)/(1+C)},
    ])


def symbolic_checks():
    coordinates = sp.symbols("a b kappa t1 t2")
    a, b, kappa, t1, t2 = coordinates
    d, c = 1/(a*(t1**2-1)), 1/(b*(t2**2-1))
    delta = a*d-b*c
    P, Q = kappa*a*b, -kappa*c*d
    Z, W = delta/(kappa*b*d), -delta/(kappa*a*c)
    gram = transverse_gram(*coordinates)
    relation = gram[:, COLUMNS]
    minor = gram.extract(ROWS, COLUMNS)
    expected = -kappa**2/((t1**2-1)**2*(t2**2-1)**2)
    assert sp.cancel(minor.det()-expected) == 0
    assert sp.cancel(P*Q*a*b*c*d-expected) == 0
    assert zero(gram-relation*minor.inv()*gram[list(ROWS), :])
    for i, j, k, ell in product(range(4), repeat=4):
        assert sp.cancel(gram[4*i+j, 4*k+ell]
                         -gram[4*ell+i, 4*j+k]) == 0
    for i, value in enumerate((P, Q, Z, W)):
        assert sp.cancel(gram[5*i, 5*i]-value) == 0
        # The three other first contractions vanish at the pure cubic i^3.
        for j in range(4):
            if i != j:
                assert gram[4*j+i, 5*i] == 0
    odd = sp.Matrix(4, 4, lambda i, j: sum(
        sp.LeviCivita(i, a, b, c)*gram[4*j+a, 4*b+c]
        for a, b, c in product(range(4), repeat=3))/6)
    assert zero(odd-sp.Rational(1, 3)*sp.diag(-1, -1, 1, 1))
    print("PASS: full rational source, fixed rank-six Gram minor, zero "
          "Schur remainder, cyclicity, four independent first contractions")
    return coordinates, gram


def fixed_checks(coordinates, gram, certificate):
    assert certificate["coefficient_field"] == "QQ"
    assert certificate["source_coordinates"] == ["a", "b", "kappa", "t1", "t2"]
    assert certificate["relation_columns_zero_based"] == list(COLUMNS)
    values = tuple(map(sp.Rational, certificate["source_point"]))
    assert values == (sp.Rational(5, 8), sp.Rational(13, 25),
                      -sp.Rational(99, 65), sp.Rational(3, 5),
                      sp.Rational(12, 13))
    a, b, kappa, t1, t2 = values
    assert a*b*kappa*(t1**2-1)*(t2**2-1)*(t1**2-t2**2) != 0
    point = dict(zip(coordinates, values))
    relation = gram[:, COLUMNS]
    data = build_tangent_data(relation.subs(point),
                             [relation.diff(z).subs(point) for z in coordinates])
    assert ["".join(map(str, w)) for w in data["normal2_words"]] == certificate["quotient2_words"]
    assert ["".join(map(str, w)) for w in data["normal3_words"]] == certificate["quotient3_words"]
    assert zero(data["theta"]*data["orbit"])
    assert zero(data["theta"]*data["parameters"])
    matrices = {name: data[name] for name in ("mu", "theta", "orbit", "parameters")}
    matrices["saturated"] = data["orbit"].row_join(data["parameters"])
    expected = {"mu": 44, "theta": 43, "orbit": 15,
                "parameters": 5, "saturated": 17}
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
    print(f"PASS: fixed QQ ranks {expected}; Theta*O=Theta*P=0; "
          f"minor residues {residues}")
    return gram.subs(point)


def infinity_identification(target, certificate):
    A, B, C = map(sp.Rational, certificate["infinity_point"])
    assert (A, B, C) == (4, -25, -sp.Rational(7, 33))
    assert A+B+C+A*B*C == 0
    assert all(x not in (0, 1, -1) for x in (A, B, C))
    relation = infinity_relation(A, B)
    data = build_tangent_data(relation)
    top = reconstructed_top(data)
    permutation = certificate["dual_basis_permutation"]
    assert permutation == [0, 3, 1, 2]
    transformed = sp.Matrix(16, 16, lambda i, j: top[
        64*permutation[i//4]+16*permutation[i % 4]
        +4*permutation[j//4]+permutation[j % 4]])
    scale = sp.Rational(certificate["top_scale"])
    assert scale == -sp.Rational(99, 200)
    assert scale*transformed == target
    permutation_matrix = sp.zeros(4)
    for new, old in enumerate(permutation):
        permutation_matrix[new, old] = 1
    transported = sp.kronecker_product(permutation_matrix,
                                      permutation_matrix)*relation
    assert rational_rank(transported.row_join(target[:, COLUMNS])) == 6
    assert rational_rank(data["theta"]) == 43
    print("PASS: all 256 top coefficients and six relations agree with "
          "the existing smooth S_infinity(4,-25,-7/33) point")


def main():
    filename = HERE.parent/"research"/"moduli"/"transverse_infinity_certificate.json"
    certificate = json.loads(filename.read_text())
    coordinates, gram = symbolic_checks()
    target = fixed_checks(coordinates, gram, certificate)
    infinity_identification(target, certificate)
    print("PASS: transverse source image certificate; AS-density and "
          "the global closure equality use the separate TeX proof")


if __name__ == "__main__":
    main()
