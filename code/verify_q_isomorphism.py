"""Exact finite certificates for Q-family isomorphisms, including h^8=-1.

The exhaustive reduction is proved in research/proofs/Q_ISOMORPHISM.tex.
This checks its identities, not an automatic classification of all algebras.
No sampling: exceptional calculations use Q(i)[h]/(h^4+epsilon*i),
for both epsilon signs; all excluded factors are checked to be units.
"""
import json
from pathlib import Path

import sympy as sp

from verify_q_iso_candidates import (
    ORDERED_WORDS, degree_two_normalizer, eigenbasis, eigenvalues,
    nakayama, relation_residuals, serialize_matrix,
    _remove_nonzero_parameter_factors,
)


def main():
    h, k = sp.symbols('h k', nonzero=True)
    a, b, c, d, p, q, r, t = sp.symbols('a b c d p q r t')
    report = {
        'status': 'PASS',
        'scope': 'Finite symbolic identities supporting the written all-parameter Q proof; not a formal proof or a global AS4 classification.',
        'proof': 'research/proofs/Q_ISOMORPHISM.tex',
        'arithmetic': 'Q(i)[h,h^-1]; exceptional quotient h^4+epsilon*i; no numerical samples',
        'exceptional': [],
    }
    units = []
    for epsilon in (1, -1):
        modulus = h**4 + epsilon*sp.I

        def reduce(value):
            num, den = sp.cancel(value).as_numer_denom()
            variables = sorted((num.free_symbols | den.free_symbols)-{h}, key=str)
            domain = sp.QQ_I.poly_ring(*variables) if variables else sp.QQ_I
            assert not (den.free_symbols-{h})
            return sp.rem(num * sp.invert(den, modulus, h, domain=sp.QQ_I),
                          modulus, h, domain=domain)

        vectors = [sp.eye(4)[:, j] for j in range(4)]
        x1, x2, x3, x4 = vectors
        yp, ym = x3+epsilon*sp.I*x4, x3-epsilon*sp.I*x4
        assert (nakayama(h)*yp-h**2*yp).applyfunc(reduce) == sp.zeros(4, 1)
        assert (nakayama(h)*ym+h**2*ym).applyfunc(reduce) == sp.zeros(4, 1)
        pairs = [(x1, x2), (x1, ym), (yp, x2), (yp, ym)]
        F = sp.Matrix.hstack(*[
            degree_two_normalizer(h)*(sp.kronecker_product(u, v)
                                     + sp.kronecker_product(v, u))
            for u, v in pairs])
        assert F[:, 0] == sp.zeros(10, 1)
        rows = [ORDERED_WORDS.index(w) for w in [(0, 2), (1, 2), (2, 2)]]
        minor = F[rows, [1, 2, 3]]
        determinant = sp.factor(minor.det())
        assert sp.expand(determinant-2*(1+epsilon*sp.I*h)*(h+1)) == 0
        for factor in (h, determinant, 1+h**2):
            inverse = sp.invert(factor, modulus, h, domain=sp.QQ_I)
            assert reduce(factor*inverse) == 1
            units.append({'modulus': str(modulus), 'factor': str(factor),
                          'inverse': str(inverse)})

        # Enumerate all eight entries permitted by the intertwiner, including
        # mixing in both repeated eigenspaces. Do not assume block diagonality.
        patterns = []
        for rho in (1, -1, sp.I, -sp.I):
            source, target = eigenvalues(h), eigenvalues(rho*h)
            allowed = [(i, j) for i in range(4) for j in range(4)
                       if reduce(target[i]-source[j]) == 0]
            assert len(allowed) == 8
            variables = sp.symbols('z0:8')
            P = sp.zeros(4)
            for pos, var in zip(allowed, variables):
                P[pos] = var
            B = eigenbasis()
            M = B*P*B.inv()
            assert (nakayama(rho*h)*M-M*nakayama(h)).applyfunc(reduce) == sp.zeros(4)
            patterns.append({'target_ratio': str(rho),
                             'allowed_eigenbasis_positions_zero_based': allowed,
                             'matrix_in_original_basis': serialize_matrix(M)})
        report['exceptional'].append({
            'epsilon': epsilon, 'modulus': str(modulus),
            'anticommutator_matrix': serialize_matrix(F),
            'column_pairs': ['x1,x2', 'x1,y_minus', 'y_plus,x2', 'y_plus,y_minus'],
            'minor_rows': ['13', '23', '33'], 'minor': serialize_matrix(minor),
            'minor_determinant': str(determinant),
            'kernel': 'span(x1 tensor x2)', 'full_intertwiner_patterns': patterns,
        })

    # After the kernel pins down the first two lines, initially allow all four
    # shear coefficients; r31,r41 alone remove them. The lower block is arbitrary.
    ell, m, n, o = sp.symbols('ell m n o')
    shears = []
    for swap in (False, True):
        M = sp.Matrix([[a, 0, p, r], [0, b, q, t],
                       [0, 0, ell, m], [0, 0, n, o]])
        if swap:
            M[:, 0], M[:, 1] = sp.Matrix([0, b, 0, 0]), sp.Matrix([a, 0, 0, 0])
        residual = relation_residuals(M, h, k)
        rows = [1, 4] if swap else [0, 1]
        equations = sp.Matrix([residual[j, rel] for rel in (2, 4) for j in rows])
        coefficient = equations.jacobian([p, q, r, t])
        assert (equations-coefficient*sp.Matrix([p, q, r, t])).applyfunc(sp.expand) == sp.zeros(4, 1)
        scale = b if swap else a
        assert sp.factor(coefficient.det()) == scale**4*(1+h**2)**2
        shears.append({'swap_first_two_lines': swap,
                       'equations': serialize_matrix(equations),
                       'determinant': str(sp.factor(coefficient.det()))})
    report['shear_elimination'] = shears
    report['exceptional_units'] = units

    M = sp.Matrix([[a, 0, 0, 0], [0, b, 0, 0],
                   [0, 0, c, d], [0, 0, -d, c]])
    equations = _remove_nonzero_parameter_factors(relation_residuals(M, h, h), h)
    expected = [c*d, (a-b)*c, (a+b)*d]
    actual_basis = sp.groebner(equations, a, b, c, d, domain=sp.QQ_I)
    expected_basis = sp.groebner(expected, a, b, c, d, domain=sp.QQ_I)
    assert all(actual_basis.reduce(f)[1] == 0 for f in expected)
    assert all(expected_basis.reduce(f)[1] == 0 for f in equations)
    report['same_parameter_relation_ideal'] = [str(f) for f in expected]
    report['conclusion_scope'] = {
        'isomorphism': 'All h,k nonzero: Q_h is graded-isomorphic to Q_k iff h=k.',
        'automorphisms': 'All h nonzero: D(u,v) J^epsilon; G_m^2 x C_2.',
        'dependencies': 'PBW/naturality and the explicit proof; run verify_q_iso_candidates.py for the four final branches and sufficiency.',
        'audit': 'Internal critical reread only; no external review or Lean formalization.',
    }
    out = Path(__file__).resolve().parents[1]/'certificates/q_isomorphism_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: Q exceptional kernel, all 8 intertwiner patterns, shear elimination, and relation ideal')


if __name__ == '__main__':
    main()
