"""Exact cubic-intersection certificates for the rank-two projection reduction.

The exhaustive Segre-line case split is proved in SEMISIMPLE22_REDUCTION.tex.
This verifier does not classify the remaining B tensors or prove their regularity.
"""
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


WORDS = list(product(range(2), repeat=3))


def cubic(terms):
    return sp.Matrix([terms.get(word, 0) for word in WORDS])


def contraction_matrix(vectors):
    columns = []
    for vector in vectors:
        for end in (0, 1):
            for letter in range(2):
                columns.append(sp.Matrix([vector[WORDS.index((letter,)+pair if end == 0 else pair+(letter,))]
                                          for pair in product(range(2), repeat=2)]))
    return sp.Matrix.hstack(*columns)


def main():
    t, alpha, beta, delta = sp.symbols('t alpha beta delta')
    e = sp.eye(4)
    xxx, yyy = cubic({(0, 0, 0): 1}), cubic({(1, 1, 1): 1})
    xyx, yxy = cubic({(0, 1, 0): 1}), cubic({(1, 0, 1): 1})
    ft = cubic({(0, 0, 1): 1, (0, 1, 0): t, (1, 0, 0): t*t})
    finf = cubic({(1, 0, 0): 1})
    path = cubic({(0, 1, 0): 1, (0, 1, 1): 1})
    cases = [('D', sp.Matrix.hstack(e[:, 0], e[:, 3]), [xxx, yyy]),
             ('X', sp.Matrix.hstack(e[:, 1], e[:, 2]), [xyx, yxy]),
             ('L_t', sp.Matrix.hstack(e[:, 0], e[:, 1]+t*e[:, 2]), [xxx, ft]),
             ('L_infinity', sp.Matrix.hstack(e[:, 0], e[:, 2]), [xxx, finf]),
             ('P', sp.Matrix.hstack(e[:, 1], e[:, 2]+e[:, 3]), [path]),
             ('nonsquare_tangent', sp.Matrix.hstack(e[:, 1], e[:, 0]+t*e[:, 3]), [])]
    reports = []
    for name, K, basis in cases:
        annihilator = sp.Matrix.vstack(*(v.T for v in K.T.nullspace()))
        constraint = sp.Matrix.vstack(sp.kronecker_product(annihilator, sp.eye(2)),
                                      sp.kronecker_product(sp.eye(2), annihilator))
        expected_rank = 8-len(basis)
        if basis:
            assert (constraint*sp.Matrix.hstack(*basis)).applyfunc(sp.expand) == sp.zeros(8, len(basis))
            assert sp.Matrix.hstack(*basis).rank() == len(basis)
            contraction = contraction_matrix(basis)
            assert (annihilator*contraction).applyfunc(sp.expand) == sp.zeros(2, contraction.cols)
            assert contraction.rank() == 2
        sample = {t: 1 if name == 'nonsquare_tangent' else 0}
        rows = list(constraint.subs(sample).T.rref()[1])
        cols = list(constraint[rows, :].subs(sample).rref()[1])
        assert len(rows) == len(cols) == expected_rank
        determinant = sp.factor(constraint[rows, cols].det())
        numerator, denominator = sp.cancel(determinant).as_numer_denom()
        if name == 'nonsquare_tangent':
            assert len(sp.Poly(numerator, t).terms()) == len(sp.Poly(denominator, t).terms()) == 1
        else:
            assert not determinant.free_symbols
        reports.append({'type': name, 'I_dimension': len(basis),
                        'constraint_rank_minor': {'rows': rows, 'columns': cols, 'determinant': str(determinant)},
                        'parameter_domain': 't nonzero' if name == 'nonsquare_tangent' else 'all t, including zero'})
    # Verify the shear identities, including the two primitive cube-root values.
    P = sp.Matrix([[alpha, beta], [0, delta]])
    P3 = sp.kronecker_product(P, P, P)
    assert (P3*ft-alpha**2*delta*ft-alpha**2*beta*(1+t+t*t)*xxx).applyfunc(sp.expand) == sp.zeros(8, 1)
    assert (P3*finf-alpha**2*delta*finf-alpha**2*beta*xxx).applyfunc(sp.expand) == sp.zeros(8, 1)
    normalized = [('D_full', [xxx, yyy]), ('D_line', [xxx+yyy]),
                  ('X_full', [xyx, yxy]), ('X_line_two_terms', [xyx+yxy]), ('X_line_one_term', [xyx]),
                  ('L_full', [xxx, ft]), ('L_line', [ft]), ('L_resonant_line', [ft+xxx]),
                  ('L_infinity_full', [xxx, finf]), ('L_infinity_line', [finf]), ('P_line', [path])]
    chart_reports = []
    for name, vectors in normalized:
        matrix = contraction_matrix(vectors)
        assert all(sp.expand(matrix[list(rows), list(cols)].det()) == 0
                   for rows in combinations(range(4), 3) for cols in combinations(range(matrix.cols), 3))
        constant_minors = [sp.factor(matrix[list(rows), list(cols)].det())
                           for rows in combinations(range(4), 2)
                           for cols in combinations(range(matrix.cols), 2)]
        constant_minors = [value for value in constant_minors if value != 0 and not value.free_symbols]
        assert constant_minors
        determinant = constant_minors[0]
        chart_reports.append({'name': name, 'contraction_rank': 2, 'constant_minor': str(determinant),
                              'restriction': 't^2+t+1=0 for the extra orbit' if name == 'L_resonant_line' else 'none'})
    # For every normalized A chart, retain all sixteen B coefficients and
    # reduce the required rank(M)=3 exactly to rank of a 4-by-6 matrix equal to 1.
    a, u, w, flattening, M, _ = candidates(0, 0)
    b = sp.symbols('b:16')
    rank_charts = []
    for name, vectors in normalized:
        vectors = vectors+[sp.zeros(8, 1)]*(2-len(vectors))
        values = {u[2*i+j]: vectors[j][i] for i in range(8) for j in range(2)}
        top = M[:4, :].subs(values)
        pivots = []
        for rows in combinations(range(4), 2):
            for cols in combinations(range(8), 2):
                determinant = sp.factor(top[list(rows), list(cols)].det())
                if determinant != 0 and determinant.free_symbols <= {a}:
                    numerator, denominator = sp.cancel(determinant).as_numer_denom()
                    if len(sp.Poly(numerator, a).terms()) == len(sp.Poly(denominator, a).terms()) == 1:
                        pivots.append((list(rows), list(cols), determinant))
        assert pivots
        rows, cols, determinant = pivots[0]
        other = [j for j in range(8) if j not in cols]
        T = top[rows, :]
        residual = (M[4:, other]-M[4:, cols]*T[:, cols].inv()*T[:, other]).subs(dict(zip(u[16:], b)))
        domain = sp.QQ_I.frac_field(t, *b)

        def reduce_a(value):
            numerator, denominator = sp.cancel(value).as_numer_denom()
            return sp.rem(numerator*sp.invert(denominator, a*a-sp.I, a, domain=domain),
                          a*a-sp.I, a, domain=domain)

        # Column rescaling removes odd powers of a. Complex conjugation of the
        # displayed coefficients gives the a^2=-i case, with identical pivots.
        residual = sp.Matrix(4, 6, lambda i, j: reduce_a(residual[i, j]/a**(2 if other[j] < 4 else 3)))
        assert all(a not in value.free_symbols for value in residual)
        assert all(sp.Poly(value, *b).total_degree() <= 1 for value in residual)
        rank_charts.append({'name': name, 'pivot_rows': rows, 'pivot_columns': cols,
                            'pivot_determinant': str(determinant),
                            'remaining_columns': other, 'rank_one_residual': str(residual),
                            'identity': 'rank(M)=2+rank(residual)',
                            'field': 'a^2=i; conjugate i for a^2=-i'})
    report = {'status': 'PASS', 'scope': 'Necessary projection ranks and exhaustive cubic normalization when a projection has rank two.',
              'intersection_spaces': reports, 'normalized_cubic_charts': chart_reports,
              'all_sixteen_B_coefficients_retained': rank_charts,
              'shear_resonance': '1+t+t^2; its two roots add a rank-one cubic orbit',
              'remaining': 'Rank-three/rank-three case, B tensor rank condition, regularity and full isomorphism orbits; independent audit.'}
    path = Path(__file__).resolve().parents[1]/'certificates/semisimple22_reduction_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: binary quadratic planes, all cubic intersections and eleven normalized rank-two charts')


if __name__ == '__main__':
    main()
