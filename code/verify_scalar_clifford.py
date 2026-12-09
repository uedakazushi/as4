"""Finite certificates for the symmetric-relation scalar Nakayama locus.

General regularity equivalence is proved in SCALAR_CLIFFORD.tex, not inferred
from the sample Hilbert computations. All polynomial identities are exact.
"""
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import sympy as sp


def monomials(variables, degree):
    return [sp.prod(variables[j] for j in word)
            for word in combinations_with_replacement(range(len(variables)), degree)]


def multiplication_matrix(quadrics, variables, degree):
    rows = monomials(variables, degree)
    columns = [sp.Poly(q*m, *variables) for q in quadrics
               for m in monomials(variables, degree-2)]
    return sp.Matrix([[q.coeff_monomial(m) for q in columns] for m in rows])


def clifford_diamonds():
    hs = sp.symbols('h:10')
    h = dict(zip(combinations_with_replacement(range(4), 2), hs))

    def step(word, slot):
        j, i = word[slot:slot+2]
        assert j >= i
        prefix, suffix = word[:slot], word[slot+2:]
        if i == j:
            return {prefix+suffix: h[i, i]}
        return {prefix+(i, j)+suffix: -1, prefix+suffix: 2*h[i, j]}

    def normal(polynomial):
        todo, result = dict(polynomial), {}
        while todo:
            word, coefficient = todo.popitem()
            slot = next((j for j in range(len(word)-1) if word[j] >= word[j+1]), None)
            if slot is None:
                result[word] = result.get(word, 0)+coefficient
            else:
                for new, factor in step(word, slot).items():
                    todo[new] = todo.get(new, 0)+coefficient*factor
        return {word: sp.expand(c) for word, c in result.items() if sp.expand(c) != 0}

    words = [word for word in product(range(4), repeat=3) if word[0] >= word[1] >= word[2]]
    for word in words:
        assert normal(step(word, 0)) == normal(step(word, 1))
    assert len(words) == 20
    return {'overlap_count': len(words), 'coefficient_ring': 'Q[h00,h01,...,h33]',
            'basis': 'sixteen square-free strictly increasing words over the central ring'}


def main():
    root = Path(__file__).resolve().parents[1]
    y = sp.symbols('y:4'); t = sp.Symbol('t')
    q = [y[i]**2-t*y[(i+1)%4]*y[(i+2)%4] for i in range(4)]
    M5 = multiplication_matrix(q, y, 5)
    assert M5.shape == (56, 80)
    columns = list(M5.subs(t, 0).rref()[1])
    determinant = sp.factor(M5[:, columns].det())
    assert sp.expand(determinant+(t**4-1)**5) == 0
    boundary = []
    for value in [1, -1, sp.I, -sp.I]:
        dimensions = [1, 4]
        for degree in range(2, 6):
            matrix = multiplication_matrix(q, y, degree).subs(t, value)
            dimensions.append(matrix.rows-matrix.rank())
        assert dimensions == [1, 4, 6, 5, 5, 5]
        boundary.append({'parameter': str(value), 'dual_dimensions_through_five': dimensions,
                         'primal_degree_three': 16+dimensions[3]})
    relations = []
    for i in range(4):
        j, k = (i+1)%4, (i+2)%4
        relation = sp.zeros(16, 1)
        relation[4*j+k] = relation[4*k+j] = 1
        relation[5*i] = t
        relations.append(relation)
    for i, j in [(0, 2), (1, 3)]:
        relation = sp.zeros(16, 1)
        relation[4*i+j] = relation[4*j+i] = 1
        relations.append(relation)
    R = sp.Matrix.hstack(*relations)
    def coefficient(word):
        counts = tuple(word.count(j) for j in range(4))
        if counts == (1, 1, 1, 1): return sp.Integer(1)
        if counts in [(2, 0, 2, 0), (0, 2, 0, 2)]: return t*t
        if counts in [(3, 0, 0, 1), (1, 3, 0, 0), (0, 1, 3, 0), (0, 0, 1, 3)]: return t
        return sp.Integer(0)
    words = list(product(range(4), repeat=4))
    w = sp.Matrix([coefficient(word) for word in words])
    F = sp.Matrix(16, 16, list(w))
    pivots = [1, 2, 3, 6, 7, 11]
    assert sp.expand(F[pivots, pivots].det()-(t**4-1)) == 0
    row_coordinates = R[pivots, :].inv()*F[pivots, :]
    assert (F-R*row_coordinates).applyfunc(sp.expand) == sp.zeros(16)
    for value in [1, -1, sp.I, -sp.I]:
        assert F.subs(t, value).rank() == 5
    ps = sp.symbols('p:16'); P = sp.Matrix(4, 4, ps); Y = sp.Matrix(y)
    conditions = []
    for quadric in q:
        variation = sum(sp.diff(quadric, y[i])*(P*Y)[i] for i in range(4))
        polynomial = sp.Poly(variation, *y)
        residual = sp.expand(variation-sum(polynomial.coeff_monomial(y[i]**2)*q[i] for i in range(4)))
        conditions += sp.Poly(residual, *y).coeffs()
    lie = sp.Matrix(conditions).jacobian(ps)
    assert lie.shape == (24, 16)
    lie_minor = sp.factor(lie[:15, :15].det())
    assert sp.expand(lie_minor+360*t**10*(t**2-2*t+2)*(t**2+2*t+2)) == 0
    assert lie*sp.Matrix(list(sp.eye(4))) == sp.zeros(24, 1)
    assert lie.subs(t, 2).nullspace() == [sp.Matrix(list(sp.eye(4)))]
    report = {'status': 'PASS', 'scope': 'Symmetric quadratic relations only; scalar Nakayama -I.',
              'universal_clifford_PBW': clifford_diamonds(),
              'finite_regularity_matrix_shape': list(M5.shape),
              'cyclic_family': {'quadrics': list(map(str, q)), 'maximal_minor_columns': columns,
                                'maximal_minor': str(determinant), 'regular_iff': 't^4 != 1',
                                'all_boundary_roots': boundary, 'top_tensor': 'coefficients depend only on the four multiplicities; see code and proof',
                                'flattening_minor_indices': pivots, 'flattening_minor': 't^4-1'},
              'generic_orbit_dimension': {'Lie_matrix_shape': list(lie.shape), 'minor_rows_and_columns': list(range(15)),
                                         'minor': str(lie_minor), 'scalar_kernel_at_t_two': True,
                                         'Grassmann_open_dimension': 24, 'generic_PGL4_orbit_dimension': 15,
                                         'generic_quotient_dimension': 9},
              'limitations': ['General equivalence uses the written complete-intersection proof.',
                             'No full GL4 orbit normal forms for quadric webs are claimed.',
                             'The general scalar Nakayama loci and independent audit remain open.',
                             'The graded Clifford regularity criterion is classical, not claimed as new.']}
    (root/'certificates/scalar_clifford_certificate.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: Clifford twenty diamonds, finite criterion, all cyclic-family boundaries, top tensor and generic orbit codimension nine')


if __name__ == '__main__':
    main()
