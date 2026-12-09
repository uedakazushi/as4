"""Exact certificate for the 19-dimensional zero horizontal bracket component.

The family is {v,x_i}=0 and d_i(F+lambda*epsilon)+g_i*v^2=0.
All-parameter AS regularity is proved in the manuscript using a normal
extension of a three-dimensional potential algebra.  These rational matrix
checks certify its explicit regular seed and its ambient component dimension;
they do not certify the complete AS4 classification.
"""
import json
from itertools import combinations_with_replacement, product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import build_tangent_data, certificate_report, rank_minor

TRIPLES = tuple(combinations_with_replacement(range(3), 3))

def relation_matrix(coefficients, lam, g, anticommutators=True):
    relations = sp.zeros(16, 6)
    if anticommutators:
        for j in range(3):
            relations[j + 1, j] = relations[4 * (j + 1), j] = 1
    cubic = dict(zip(TRIPLES, coefficients))
    for i, j, k in product(range(3), repeat=3):
        relations[4 * (j + 1) + k + 1, i + 3] = (
            cubic[tuple(sorted((i, j, k)))] + lam * sp.LeviCivita(i, j, k))
    for i in range(3):
        relations[0, i + 3] = g[i]
    return relations

def ideal_matrix(relations, generators, degree):
    columns = []
    for position in range(degree - 1):
        for left in product(range(generators), repeat=position):
            for right in product(range(generators), repeat=degree-position-2):
                for j in range(relations.cols):
                    vector = sp.zeros(generators**degree, 1)
                    for a, b in product(range(generators), repeat=2):
                        index = 0
                        for letter in left + (a, b) + right:
                            index = generators * index + letter
                        vector[index] = relations[generators * a + b, j]
                    columns.append(vector)
    return sp.Matrix.hstack(*columns)

def exact_rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rank()

def certificate():
    coefficients = [2 if len(set(t)) == 1 else 1 if len(set(t)) == 3 else 0
                    for t in TRIPLES]
    cubic = dict(zip(TRIPLES, coefficients))
    lam, g = sp.Integer(1), [sp.Integer(i) for i in (1, 2, 3)]
    relations = relation_matrix(coefficients, lam, g)
    derivatives = []
    for j in range(10):
        direction = [0] * 10
        direction[j] = 1
        derivatives.append(relation_matrix(direction, 0, [0, 0, 0], False))
    derivatives.append(relation_matrix([0]*10, 1, [0, 0, 0], False))
    for j in range(3):
        direction = [0] * 3
        direction[j] = 1
        derivatives.append(relation_matrix([0]*10, 0, direction, False))

    def phi(word):
        count = word.count(0)
        if count == 3:
            return g[next(a-1 for a in word if a)]
        if count == 1:
            position = word.index(0)
            remainder = word[position+1:] + word[:position]
            i, j, k = [a-1 for a in remainder]
            return cubic[tuple(sorted((i, j, k)))] + lam*sp.LeviCivita(i, j, k)
        return sp.Integer(0)

    for word in product(range(4), repeat=4):
        assert phi(word) == phi(word[1:] + word[:1])
    gram = sp.Matrix(16, 16, lambda a, b: phi((a//4, a%4, b//4, b%4)))
    assert exact_rank(gram) == 6
    assert exact_rank(gram.row_join(relations)) == 6
    first = sp.Matrix(4, 64, lambda a, b: phi((a, b//16, (b//4)%4, b%4)))
    assert exact_rank(first) == 4
    odd = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*phi((b, i, j, k))
        for i, j, k in product(range(4), repeat=3))/6)
    assert odd == sp.diag(1, -sp.Rational(1, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
    symmetric = sp.Matrix.vstack(*[
        relations[4*a+b, :] if a == b else relations[4*a+b, :] + relations[4*b+a, :]
        for a in range(4) for b in range(a, 4)])
    assert exact_rank(symmetric) == 6

    horizontal = [4*(j+1)+k+1 for j, k in product(range(3), repeat=2)]
    core = relations.extract(horizontal, range(3, 6))
    assert exact_rank(core) == 3
    assert exact_rank(ideal_matrix(core, 3, 3)) == 17
    assert exact_rank(ideal_matrix(core, 3, 4)) == 66
    # Dividing the three columns by two gives x^2+yz, y^2+zx, z^2+xy,
    # the regular P1 point (a,b)=(1,0) in the published ternary classification.
    data = build_tangent_data(relations, derivatives)
    report = certificate_report(data)
    assert report['degree3_rank_minor']['rank'] == 44
    assert report['tangent_rank_minor']['rank'] == 41
    assert report['orbit_rank_minor']['rank'] == 15
    assert report['parameter_rank_minor']['rank'] == 13
    assert report['saturated_family_rank_minor']['rank'] == 19
    report.update({
        'component': 'zero horizontal bracket',
        'field': 'QQ',
        'seed': {'Fiii': 2, 'F012': 1, 'other_F': 0, 'lambda': 1, 'g': [1,2,3]},
        'relation_rank_minor': rank_minor(relations),
        'cyclic_top_and_relation_image_verified': True,
        'first_and_middle_contraction_ranks': [4,6],
        'symmetric_relation_projection_rank': 6,
        'odd_operator': ['1','-1/3','-1/3','-1/3'],
        'core_dimensions': {'degree_three': 10, 'degree_four': 15},
        'AS_input': 'Manuscript normal-extension proof; LBSV Theorem 2.6 and Corollary 2.7; IS published P1.'
    })
    return report

if __name__ == '__main__':
    print(json.dumps(certificate(), ensure_ascii=False, indent=2))
