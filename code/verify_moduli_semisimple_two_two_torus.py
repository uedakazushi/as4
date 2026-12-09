#!/usr/bin/env python3
"""Exact exceptional-torus twists of the semisimple (2,2) source.

The all-parameter AS and Koszul input is the existing first-table theorem,
not a finite-rank test. This checker verifies the four symbolic source
identifications, coordinate normalizations, universal Nakayama identity,
and fixed characteristic-zero minors certifying a 15-dimensional component.
Dependencies: Python, SymPy, moduli_tangent.py, sem22_relations.py.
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
from moduli_tangent import relation_matrix, build_tangent_data
from sem22_relations import first_table, right_twist


def torus_family(z, C=1, kappa=sp.I):
    z, C, kappa = map(sp.sympify, (z, C, kappa))
    return relation_matrix([
        {(0, 1): 1, (3, 2): z},
        {(1, 0): 1, (2, 3): 1/z},
        {(0, 3): 1, (1, 2): -z/C},
        {(3, 0): 1, (2, 1): 1/(z*C)},
        {(0, 2): 1, (2, 0): kappa},
        {(1, 3): 1, (3, 1): kappa}])


def zero(matrix):
    return all(sp.cancel(entry) == 0 for entry in matrix)


def nullspace(matrix):
    return DomainMatrix.from_Matrix(matrix).to_field().nullspace().to_Matrix().T


def universal_top_and_nakayama(relation):
    """Construct the actual relation intersections, over QQ(i)(z)."""
    words2 = list(product(range(4), repeat=2))
    words3 = list(product(range(4), repeat=3))
    words4 = list(product(range(4), repeat=4))
    index3 = {word: i for i, word in enumerate(words3)}
    index4 = {word: i for i, word in enumerate(words4)}
    left3, right3 = sp.zeros(64, 24), sp.zeros(64, 24)
    for a, j in product(range(4), range(6)):
        for r, word in enumerate(words2):
            left3[index3[(a,) + word], 6*a+j] = relation[r, j]
            right3[index3[word + (a,)], 4*j+a] = relation[r, j]
    kernel3 = nullspace(left3.row_join(-right3))
    assert kernel3.cols == 4
    W3 = left3*kernel3[:24, :]
    left4, right4 = sp.zeros(256, 16), sp.zeros(256, 16)
    for a, j in product(range(4), range(4)):
        for r, word in enumerate(words3):
            left4[index4[(a,) + word], 4*a+j] = W3[r, j]
            right4[index4[word + (a,)], 4*j+a] = W3[r, j]
    kernel4 = nullspace(left4.row_join(-right4))
    assert kernel4.cols == 1
    top = left4*kernel4[:16, :]
    scale = next(entry for entry in top if entry != 0)
    top = top.applyfunc(lambda entry: sp.cancel(entry/scale))
    original = sp.Matrix(4, 64, list(top))
    rotated = sp.Matrix(4, 64,
                        lambda a, r: top[index4[words3[r] + (a,)]])
    pivots = list(DomainMatrix.from_Matrix(rotated).to_field().rref()[1])
    assert len(pivots) == 4
    nakayama = (-original[:, pivots]*rotated[:, pivots].inv()).applyfunc(sp.factor)
    assert zero(nakayama*rotated + original)
    return top, nakayama


def main():
    z, C, d, a, b = sp.symbols("z C d a b", nonzero=True)
    for lam, epsilon in product((sp.I, -sp.I), (1, -1)):
        source = first_table(0, 0, lam, 0, 0, C)
        H = sp.diag(1, z, epsilon, epsilon*z)
        target = torus_family(epsilon*z, epsilon*C, epsilon*lam)
        column_change = sp.diag(1/z, 1, epsilon/z, 1,
                                epsilon*(1-lam), epsilon*(1-lam)/z)
        assert zero(right_twist(source, H)-target*column_change)
    print("PASS: all four exceptional-torus source identities, all 96 coefficients")

    D = sp.diag(d, 1, 1, d)
    P = sp.zeros(4)
    for j, image in enumerate((2, 3, 0, 1)):
        P[image, j] = 1
    for kappa in (sp.I, -sp.I):
        relation = torus_family(z, C, kappa)
        assert zero(sp.kronecker_product(D, D)*relation
                    - torus_family(z, C*d**2, kappa)
                    * sp.diag(d, d, d**2, d**2, d, d))
        permutation = (1, 0, 3, 2, 4, 5)
        target = torus_family(z, -1/C, -kappa)[:, permutation]
        assert zero(sp.kronecker_product(P, P)*relation
                    - target*sp.diag(z, 1/z, -z/C, 1/(z*C), kappa, kappa))
    print("PASS: C normalization and kappa sign identification, symbolically")

    relation = torus_family(z)
    H = sp.diag(a, b, a, b)
    assert zero(sp.kronecker_product(H, H)*relation
                - relation*sp.diag(a*b, a*b, a*b, a*b, a*a, b*b))
    top, nakayama = universal_top_and_nakayama(relation)
    words = list(product(range(4), repeat=4))
    index = {word: j for j, word in enumerate(words)}
    base_top = sp.zeros(256, 1)
    for word in ((0, 1, 0, 1), (1, 0, 1, 0),
                 (2, 3, 2, 3), (3, 2, 3, 2)):
        base_top[index[word]] += 1
    for word in ((0, 3, 0, 3), (3, 0, 3, 0),
                 (1, 2, 1, 2), (2, 1, 2, 1)):
        base_top[index[word]] -= sp.I
    for word, coefficient in (((0, 1, 3, 2), 1), ((0, 2, 3, 1), 1),
                              ((0, 2, 1, 3), -sp.I), ((0, 3, 1, 2), sp.I)):
        for _ in range(4):
            base_top[index[word]] += coefficient
            word = word[-1:] + word[:-1]
    explicit_top = sp.Matrix([
        sp.cancel(z**(4-sum(j for j, a in enumerate(word) if a in (1, 3)))
                  * base_top[index[word]]) for word in words])
    assert zero(top-explicit_top)
    assert nakayama == sp.diag(-z**-2, -z**2, -z**-2, -z**2)
    assert sp.cancel(nakayama.det()) == 1
    assert sum(entry != 0 for entry in top) == 24
    # A Laurent top with one coefficient 1 has a nonzero specialization at
    # every z!=0. The universal rational identity thus extends throughout.
    for entry in top:
        denominator = sp.fraction(sp.cancel(entry))[1]
        assert len(sp.Poly(denominator, z).terms()) == 1
    print("PASS: two-dimensional automorphism torus; all 256 universal Nakayama equations")

    filename = "semisimple_two_two_torus_certificate.json"
    candidates = (HERE.parent / "research" / "moduli" / filename,
                  HERE / filename, HERE / "torus_normalized_certificate.json")
    path = next(path for path in candidates if path.is_file())
    certificate = json.loads(path.read_text())
    data = build_tangent_data(relation.subs(z, 2), [relation.diff(z).subs(z, 2)],
                              coefficient_domain=sp.QQ.algebraic_field(sp.I))
    assert ["".join(map(str, w)) for w in data["normal2_words"]] == certificate["quotient2_words"]
    assert ["".join(map(str, w)) for w in data["normal3_words"]] == certificate["quotient3_words"]
    assert zero(data["theta"]*data["orbit"])
    assert zero(data["theta"]*data["parameters"])
    matrices = {
        "degree3_rank_minor": data["mu"],
        "tangent_rank_minor": data["theta"],
        "orbit_rank_minor": data["orbit"],
        "parameter_rank_minor": data["parameters"],
        "saturated_family_rank_minor": data["orbit"].row_join(data["parameters"])
    }
    assert [certificate[key]["rank"] for key in matrices] == [44, 45, 14, 1, 15]
    for key, matrix in matrices.items():
        fixed = certificate[key]
        minor = matrix.extract(fixed["rows_zero_based"], fixed["columns_zero_based"])
        assert minor.shape == (fixed["rank"], fixed["rank"])
        determinant = minor.det(method="domain-ge")
        assert sp.cancel(determinant-sp.sympify(fixed["determinant"])) == 0
        assert determinant != 0
    assert data["theta"].shape == (80, 60)
    print("PASS: fixed exact minors (mu,Theta,O,P,OP)=(44,45,14,1,15)")
    print("PASS: tangent and saturated-image dimension 15, general Aut dimension 2")


if __name__ == "__main__":
    main()
