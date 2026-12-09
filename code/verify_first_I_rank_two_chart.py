#!/usr/bin/env python3
"""Exact universal Schur identities and the actual first-I (0,1) jet chart.

SymPy rational polynomial arithmetic; no sample-point tests. The original
Pfaffian reduction is a universal polynomial identity, then substituted in
the literal N. This does not test AS regularity or eliminate the chart.
"""
import argparse
from functools import cache
import hashlib
import itertools
import json
from pathlib import Path
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ['certificates/finite_cubic_descent.json',
          'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json']


def alternating(n, prefix):
    m = s.zeros(n)
    for i, j in itertools.combinations(range(n), 2):
        m[i, j] = s.Symbol(f'{prefix}{i}_{j}')
        m[j, i] = -m[i, j]
    return m


def pf(m):
    @cache
    def rec(ids):
        if not ids:
            return s.Integer(1)
        return s.expand(sum((-1)**(j+1)*m[ids[0], ids[j]]*
                            rec(ids[1:j]+ids[j+1:]) for j in range(1, len(ids))))
    return rec(tuple(range(m.rows)))


def zero(expr):
    assert s.expand(expr) == 0


def coadj(u):
    # P U^{-1}; sign checked independently by multiplication below.
    z = s.zeros(u.rows)
    for i, j in itertools.combinations(range(u.rows), 2):
        keep = [k for k in range(u.rows) if k not in (i, j)]
        z[i, j] = (-1)**(i+j)*pf(u.extract(keep, keep))
        z[j, i] = -z[i, j]
    return z


def verify():
    m = alternating(8, 'z')
    u, b = m[:6, :6], m[:6, 6:]
    p, adj = pf(u), coadj(u)
    for entry in u*adj-p*s.eye(6):
        zero(entry)
    # All 15 bordered Pfaffians of the actual matrix are substitutions of
    # this identity, with the first six indices in their original order.
    border = s.expand(p*m[6, 7]+(b.T*adj*b)[0, 1])
    zero(pf(m)-border)
    assert s.expand(pf(m)-(p*m[6, 7]-(b.T*adj*b)[0, 1])) != 0

    a = alternating(5, 'a')
    da = alternating(5, 'd')
    q, dq = [], []
    for i, j in itertools.combinations(range(2, 5), 2):
        keep = [0, 1, i, j]
        expr = a[0, 1]*a[i, j]-a[0, i]*a[1, j]+a[1, i]*a[0, j]
        zero(pf(a.extract(keep, keep))-expr)
        deriv = sum(s.diff(expr, a[k, l])*da[k, l]
                    for k, l in itertools.combinations(range(5), 2))
        eps = s.Symbol('eps')
        zero(s.expand(pf((a+eps*da).extract(keep, keep))).coeff(eps, 1)-deriv)
        q.append(expr)
        dq.append(deriv)
    # Remaining two principal Pfaffians lie in the localized three-generator
    # ideal; verify their explicit syzygies without taking radicals.
    e23, e24, e34 = q
    zero(a[0, 1]*pf(a.extract([0, 2, 3, 4], [0, 2, 3, 4]))-
         (a[0, 2]*e34-a[0, 3]*e24+a[0, 4]*e23))
    zero(a[0, 1]*pf(a.extract([1, 2, 3, 4], [1, 2, 3, 4]))-
         (a[1, 2]*e34-a[1, 3]*e24+a[1, 4]*e23))

    raw = [json.loads((ROOT/path).read_text()) for path in INPUTS]
    r, t, h = s.symbols('r t h')
    v = s.symbols('v0:12')
    x, y = r**2+2/r, 2*r+r**-2
    def parse(text):
        return s.sympify(text.replace('^', '**'), locals={'x': x, 'y': y, 't': t})
    pencil = raw[0]['alternating_pencil']['coefficient_matrices']
    ah = s.Matrix(5, 5, lambda i, j: s.expand(sum(v[k]*sum(parse(pencil[k][i][j][l])*h**l
                                                   for l in range(3)) for k in range(12))))
    ar, dr, ass = [z.applyfunc(s.expand) for z in
                   (ah.subs(h, r), ah.diff(h).subs(h, r), ah.subs(h, r**-2))]
    for mat in (ar, dr, ass):
        assert mat+mat.T == s.zeros(5)
    substitution = {a[i, j]: ar[i, j] for i, j in itertools.combinations(range(5), 2)}
    substitution.update({da[i, j]: dr[i, j] for i, j in itertools.combinations(range(5), 2)})
    eqs = [s.expand(z.xreplace(substitution)) for z in q+dq]
    # Actual coefficient check against differentiating actual 4x4 Pfaffians.
    for num, (i, j) in enumerate(itertools.combinations(range(2, 5), 2)):
        ids = [0, 1, i, j]
        f = pf(ah.extract(ids, ids))
        zero(f.subs(h, r)-eqs[num])
        zero(s.diff(f, h).subs(h, r)-eqs[num+3])
    assert eqs[0] != 0 and ar[0, 1] != 0
    n = raw[1]['global_kernel_numerator']
    assert len(n) == 66 and all(len(row) == 12 for row in n)
    phi = s.zeros(12)
    for (i, j), row in zip(itertools.combinations(range(12), 2), n):
        phi[i, j] = s.expand(sum(parse(z)*vv for z, vv in zip(row, v)))
        phi[j, i] = -phi[i, j]
    # Fix and serialize literal entry maps, so the reduction can be resumed
    # without expanding the 15 potentially very large quartics.
    def entries(mat):
        return {f'{i},{j}': str(mat[i, j]) for i, j in itertools.combinations(range(mat.rows), 2)}
    return {
        'status': 'PASS_EXACT_RANK_TWO_CHART',
        'coefficient_ring': 'QQ[r,r^-1,t,((r^3+2)(2r^3+1)(r^3-1)(t^2-4))^-1][v0,...,v11,P^-1,a01^-1]',
        'inputs': {path: hashlib.sha256((ROOT/path).read_bytes()).hexdigest() for path in INPUTS},
        'chart': [0, 1], 'A0': entries(ar), 'Ajet': entries(dr), 'As': entries(ass),
        'six_value_jet_equations': [str(z) for z in eqs],
        'simple_root_equations': 'five principal 4x4 Pfaffians of As',
        'Phi': entries(phi),
        'original_reduction': {
            'U_indices': list(range(6)), 'P': 'Pf(U)',
            'adjugate': 'D_ij=(-1)^(i+j) Pf(U deleting i,j), i<j; D_ji=-D_ij',
            'fifteen_residuals': 'P*Phi_ij + Phi_[0:6,i]^T D Phi_[0:6,j], 6<=i<j<12',
            'identity': 'residual_ij=Pf(Phi_[0,1,2,3,4,5,i,j])',
            'ideal_equality_scope': 'after inverting P: all 495 principal 8-Pfaffians equal ideal of fifteen residuals'},
        'universal_checks': {'U_times_adjugate_entries': 36, 'bordered_8_Pfaffian': True,
                             'three_4_Pfaffians_and_derivatives': True, 'two_syzygies': True,
                             'actual_six_coefficient_identities': True, 'wrong_border_sign_rejected': True},
        'limits': ['No chart elimination or AS sufficiency.',
                   'FD9, Q15 necessity and rank-zero exclusion are manuscript dependencies, not reverified here.',
                   'Universal congruence and localized ideal arguments are proved in the manuscript.',
                   'No symmetry of the original AS family is asserted.']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = verify()
    path = ROOT/'certificates/first_I_rank_two_chart.json'
    if args.write_certificate:
        path.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(path.read_text()) == result, 'Certificate mismatch'
    print(result['status'])
