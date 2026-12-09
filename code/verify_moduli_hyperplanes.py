#!/usr/bin/env python3
"""Exact component certificates for eleven triple-eigenvalue families.

All-parameter AS regularity is a separate input: the current proofs
SEMISIMPLE_DIRECT334_CUBIC_NORMAL_HYPERPLANES.tex (CH2),
SEMISIMPLE_DIRECT335_CUBIC_NONNORMAL_HYPERPLANES.tex (CN1), and
SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE.tex (QH2).
The parameter domains below are smooth and irreducible for each fixed root.
The six relations are written here independently of the JSON atlas.

This program computes degree-three tangent spaces, orbit and family
derivatives, fixed maximal minors, and a degree-one-center separation.
It does not infer AS regularity or exhaustive coverage from finite ranks.
No certificates are overwritten. Only SymPy and moduli_tangent are used.
"""

import json

import sympy as sp

from moduli_tangent import (
    WORD_INDEX2, build_tangent_data, certificate_report, rank_minor,
    relation_matrix,
)


def normal_positive(h, a, b, c, d0, d1, d2):
    """CH2, epsilon=delta=1, h=+/-1, c nonzero; order x,y,z,t."""
    return relation_matrix([
        {(0, 1): 1, (1, 0): -1},
        {(0, 2): 1, (2, 0): -1},
        {(2, 2): 1, (0, 0): a, (0, 1): b, (1, 1): c},
        {(3, 0): 1, (0, 3): -h},
        {(3, 1): 1, (1, 3): -h},
        {(3, 3): 1, (0, 0): d0, (0, 1): d1, (1, 0): d1,
         (1, 1): d2, (1, 2): c, (2, 0): b, (2, 1): c},
    ])


def nonnormal_positive(a, d):
    """CN1, epsilon=1, h=m=1; (a,d) arbitrary."""
    return relation_matrix([
        {(0, 0): 1, (1, 1): 1},
        {(0, 2): 1, (2, 0): -1},
        {(2, 2): 1, (0, 0): a, (0, 1): 1, (1, 0): 1},
        {(3, 0): 1, (1, 3): 1},
        {(3, 1): 1, (0, 3): -1},
        {(3, 3): 1, (0, 1): d, (1, 0): -d,
         (1, 2): 1, (2, 1): -1},
    ])


def quartic_one(m, a, d, ell):
    """QH2 row 1, h=i; m nonzero, a,d,ell arbitrary."""
    return relation_matrix([
        {(0, 0): 1, (1, 1): 1},
        {(3, 0): 1, (1, 3): sp.I},
        {(3, 1): 1, (0, 3): -sp.I},
        {(2, 2): 1, (0, 0): 1},
        {(0, 2): 1, (2, 0): 1, (0, 0): a,
         (0, 1): m, (1, 0): m},
        {(3, 3): 1, (0, 0): d, (0, 1): ell, (1, 0): ell,
         (1, 2): m, (2, 1): m},
    ])


def quartic_two(m, d, ell):
    """QH2 row 2, h=i; m nonzero, d,ell arbitrary."""
    return relation_matrix([
        {(0, 0): 1, (1, 1): 1},
        {(3, 0): 1, (1, 3): sp.I},
        {(3, 1): 1, (0, 3): -sp.I},
        {(2, 2): 1, (0, 0): -1},
        {(0, 2): 1, (2, 0): -1, (0, 1): -m, (1, 0): m},
        {(3, 3): 1, (0, 0): d, (0, 1): ell, (1, 0): ell,
         (1, 2): m, (2, 1): m},
    ])


def quartic_four(h, m, a):
    """QH2 row 4, h^2=-1; m nonzero, a arbitrary."""
    return relation_matrix([
        {(0, 1): 1, (1, 0): -1},
        {(3, 0): 1, (0, 3): -h},
        {(3, 1): 1, (1, 3): -h},
        {(2, 2): 1, (0, 0): 1},
        {(0, 2): 1, (2, 0): 1, (0, 0): a, (1, 1): m},
        {(3, 3): 1, (1, 2): m, (2, 1): -m},
    ])


def quartic_five(p, h, m, d):
    """QH2 row 5, p^2=-1, p*h^2=-1; m nonzero, d arbitrary."""
    return relation_matrix([
        {(0, 1): 1, (1, 0): -p},
        {(3, 0): 1, (0, 3): -p*h},
        {(3, 1): 1, (1, 3): -h},
        {(2, 2): 1, (0, 0): -1},
        {(0, 2): 1, (2, 0): -1, (1, 1): m},
        {(3, 3): 1, (0, 1): d, (1, 2): -m, (2, 1): p*m},
    ])


def cases():
    a, b, c, d0, d1, d2, m, d, ell = sp.symbols('a b c d0 d1 d2 m d ell')
    for h in (1, -1):
        yield ('CH_positive_' + ('plus' if h == 1 else 'minus'),
               normal_positive(h, a, b, c, d0, d1, d2),
               [a, b, c, d0, d1, d2],
               {a: 2, b: 3, c: 5, d0: 7, d1: 11, d2: 13}, 18, sp.QQ)
    yield ('CN_positive', nonnormal_positive(a, d), [a, d], {a: 2, d: 3}, 17, sp.QQ)
    fi = sp.QQ.algebraic_field(sp.I)
    yield ('QH_row1', quartic_one(m, a, d, ell), [m, a, d, ell],
           {m: 2, a: 3, d: 5, ell: 7}, 19, fi)
    yield ('QH_row2', quartic_two(m, d, ell), [m, d, ell],
           {m: 2, d: 5, ell: 7}, 18, fi)
    for sign in (1, -1):
        yield ('QH_row4_' + ('plus' if sign == 1 else 'minus'),
               quartic_four(sign*sp.I, m, a), [m, a], {m: 2, a: 3}, 16, fi)
    zeta = (1 + sp.I)/sp.sqrt(2)
    f8 = sp.QQ.algebraic_field(zeta)
    for power in (1, 3, 5, 7):
        h = sp.expand(zeta**power)
        p = sp.simplify(-h**-2)
        assert sp.simplify(p**2 + 1) == 0
        assert sp.simplify(p*h**2 + 1) == 0
        yield (f'QH_row5_root{power}', quartic_five(p, h, m, d), [m, d],
               {m: 2, d: 5}, 16, f8)


def center_constraint(data):
    blocks = []
    for generator in range(4):
        bracket = sp.zeros(16, 4)
        for coefficient in range(4):
            bracket[WORD_INDEX2[(coefficient, generator)], coefficient] += 1
            bracket[WORD_INDEX2[(generator, coefficient)], coefficient] -= 1
        blocks.append(data['quotient2'] * bracket)
    return sp.Matrix.vstack(*blocks)


def verify():
    results = []
    for name, relation, variables, point, dimension, field in cases():
        data = build_tangent_data(
            relation.subs(point), [relation.diff(v).subs(point) for v in variables],
            coefficient_domain=field,
        )
        report = certificate_report(data)
        assert report['degree3_rank_minor']['rank'] == 44
        assert report['tangent_rank_minor']['rank'] == 60-dimension
        assert report['orbit_rank_minor']['rank'] == 15
        assert report['saturated_family_rank_minor']['rank'] == dimension
        assert report['theta_orbit_zero'] and report['theta_parameters_zero']
        center = rank_minor(center_constraint(data), coefficient_domain=field)
        if name == 'CH_positive_plus':
            assert center['rank'] == 3
            assert center_constraint(data)[:, 0] == sp.zeros(40, 1)
        if name == 'CH_positive_minus':
            assert center['rank'] == 4
        report.update({'family': name, 'status': 'PASS',
                       'parameters': {str(k): str(v) for k, v in point.items()},
                       'center_constraint': center,
                       'dimensions': {'relation': dimension, 'generic_automorphism': 1,
                                      'rational_isomorphism_quotient': dimension-15,
                                      'GL4_stack': dimension-16}})
        results.append(report)
    assert len(results) == 11
    return {'status': 'PASS', 'certified_family_count': 11, 'certificates': results,
            'scope': 'Exact local certificates; all-parameter AS and pairwise nonisomorphism require the manuscript proofs.'}


if __name__ == '__main__':
    print(json.dumps(verify(), ensure_ascii=False, indent=2))
