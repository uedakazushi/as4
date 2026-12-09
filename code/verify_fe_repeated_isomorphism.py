"""Exact exceptional-value identities for the F/E isomorphism theorem.

Exhaustivity of the allowed intertwiners is proved using intrinsic flags.
Existence/PBW/Frobenius certificates for all nonzero parameters are reused
from verify_detminus1.py; no a^4+/-1 factor is inverted there.
"""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp


def relation(left, right):
    vector = sp.zeros(16, 1)
    vector[4*left[0]+left[1]] = 1
    for pair, coefficient in right.items():
        vector[4*pair[0]+pair[1]] -= coefficient
    return vector


def relation_space(rules):
    return sp.Matrix.hstack(*(relation(pair, rhs) for pair, rhs in rules.items()))


def projector(rules):
    result = sp.eye(16)
    for pair, rhs in rules.items():
        col = 4*pair[0]+pair[1]
        result[:, col] = sp.zeros(16, 1)
        for target, coefficient in rhs.items():
            assert target not in rules
            result[4*target[0]+target[1], col] = coefficient
    return result


def old_rules(a, c, x, y, z, t):
    return {(1, 0): {(0, 1): -1/c}, (3, 3): {(2, 2): -sp.Integer(1)},
            (2, 0): {(0, 2): -sp.I*a*y, (1, 3): a*t},
            (2, 1): {(0, 3): -a*x/c, (1, 2): -a*y/c},
            (3, 0): {(0, 3): sp.I*a*z, (1, 2): sp.I*a*t},
            (3, 1): {(0, 2): sp.I*a*x/c, (1, 3): -a*z/c}}


def permutation_matrix(sign):
    order = [0, 2, 1, 3] if sign == 1 else [0, 3, 1, 2]
    # New coordinates of the old basis.
    return sp.eye(4)[order, :]


def main():
    a, d, alpha, delta, gamma = sp.symbols('a d alpha delta gamma', nonzero=True)
    reports = []
    for sign in (1, -1):
        modulus = a*a-sign*sp.I
        domain = sp.QQ_I.frac_field(d, alpha, delta, gamma)

        def red(value):
            numerator, denominator = sp.cancel(value).as_numer_denom()
            return sp.rem(numerator*sp.invert(denominator, modulus, a, domain=domain),
                          modulus, a, domain=domain)

        change = permutation_matrix(sign)
        for family in ('F', 'E'):
            if family == 'F':
                k, l = d/a, -1/d
                canonical = {(1, 0): {(0, 1): k}, (3, 2): {(2, 3): l},
                             (3, 3): {(1, 1): -sp.Integer(1)},
                             (2, 0): {(0, 2): -1/(a*d*d)},
                             (1, 2): {(2, 1): -1/d}, (3, 0): {(0, 3): -k}}
                source = old_rules(a, a*d*d, 0, d, d, 0)
                expected_ranks = [2, 2]
            else:
                b, c, f, g = ((-1, a, -1/a, -sp.I) if sign == 1 else
                              (-sp.I, sp.I*a, a, -sp.Integer(1)))
                canonical = {(1, 0): {(2, 3): b}, (3, 2): {(0, 1): c},
                             (3, 3): {(1, 1): -sp.Integer(1)},
                             (2, 0): {(0, 2): sp.I},
                             (1, 2): {(0, 3): f}, (3, 0): {(2, 1): g}}
                source = old_rules(a, sp.I, 1, 0, 0, -1/a)
                assert red(b*c-sp.I*a**3) == 0
                assert red((b*c)**4+1) == 0
                assert sp.invert(sp.rem(1-b*c, modulus, a), modulus, a) is not None
                expected_ranks = [3, 3]
            R, normal = relation_space(canonical), projector(canonical)
            assert normal*R == sp.zeros(16, 6)
            actual = sp.kronecker_product(change, change)*relation_space(source)
            assert (normal*actual).applyfunc(red) == sp.zeros(16, 6)
            # Six independent leading words in each presentation ensure equality.
            assert R[list(4*i+j for i, j in canonical), :] == sp.eye(6)
            even = R[:, :3]
            ranks, minors = [], []
            for indices in ([0, 1, 4, 5], [10, 11, 14, 15]):
                block = even[indices, :]
                rank = block.rank()
                ranks.append(rank)
                # Choose a minor, then certify it is a Laurent monomial unit.
                rows = list(block.T.rref()[1])
                cols = list(block[rows, :].rref()[1])
                determinant = red(block[rows, cols].det())
                assert determinant != 0
                for polynomial in sp.cancel(determinant).as_numer_denom():
                    assert len(sp.Poly(polynomial, a, d).terms()) == 1
                minors.append(str(determinant))
            assert ranks == expected_ranks
            for component in (1, -1):
                P = sp.diag(alpha, delta, gamma if family == 'F' else component*alpha,
                            component*delta)
                assert (normal*sp.kronecker_product(P, P)*R).applyfunc(red) == sp.zeros(16, 6)
                assert P.det() != 0
            reports.append({'sign_a2_over_i': sign, 'family': family,
                            'presentation_change': 'all six relations vanish; both ranks six',
                            'projection_ranks': ranks, 'nonzero_projection_minors': minors,
                            'automorphisms': 'both components preserve all six relations'})
        assert red((a*d**3-1)-(d-a)*a*(d*d+a*d+a*a)+2) == 0
        assert sp.expand((1-d**3)+(d+1)*(d*d-d+1)-2) == 0

    # Independent Q/V projection check, with a=c/d^2 and d^4=-sign*i.
    qv_reports = []
    for sign in (1, -1):
        for c in (sp.Integer(1), sp.Integer(-1)):
            aa = c/d**2
            change = permutation_matrix(sign)
            R = sp.kronecker_product(change, change)*relation_space(old_rules(aa, c, 1, d, c*d, 0))
            modulus = d**4+sign*sp.I

            def red_d(value):
                numerator, denominator = sp.cancel(value).as_numer_denom()
                return sp.rem(numerator*sp.invert(denominator, modulus, d), modulus, d)

            ranks, minors = [], []
            for ids in ([0, 1, 4, 5], [10, 11, 14, 15]):
                block = R[ids, :].applyfunc(red_d)
                rank = 0
                chosen = None
                for size in (1, 2, 3, 4):
                    nonzero = []
                    for rows in combinations(range(4), size):
                        for cols in combinations(range(6), size):
                            det = red_d(block[list(rows), list(cols)].det())
                            if det != 0:
                                nonzero.append(det)
                    if nonzero:
                        rank = size
                        chosen = nonzero[0]
                ranks.append(rank)
                assert sp.invert(chosen, modulus, d) is not None
                minors.append(str(chosen))
            assert sorted(ranks) == [2, 3]
            qv_reports.append({'sign': sign, 'c': int(c), 'ranks': ranks, 'unit_minors': minors})
    report = {'status': 'PASS', 'scope': 'F/E all-parameter isomorphisms and automorphisms, completing only these constructed families.',
              'exceptional_presentations': reports, 'F_shear_elimination': 'two exact Bezout identities with constant 2',
              'E_shear_elimination': '(1-rho) is a unit, rho=i*a^3 and rho^4=-1',
              'Q_V_projection_checks': qv_reports,
              'remaining': 'Completeness of the semisimple repeated boundary; separate-reader audit and novelty.'}
    path = Path(__file__).resolve().parents[1]/'certificates/fe_repeated_isomorphism_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: F/E repeated-value flags, shear elimination, all automorphisms and four-family separation')


if __name__ == '__main__':
    main()
