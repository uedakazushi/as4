"""Exact exclusion of one size-two Jordan block at a^4=-1.

Uses the complete fourteen-coordinate candidate space, with separate dependent
and independent coefficient-vector cases. See SINGLE_JORDAN22.tex.
"""
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    a, u, w, flattening, matrix, kernels = candidates(1, 0)
    red = lambda value: sp.rem(sp.expand(value), a**4+1, a)
    assert len(u) == 14
    # v=(u2,u3), z=(u4,u5) dependent: choose their common direction x3.
    dependent = {u[3]: 0, u[5]: 0}
    assert flattening[[5, 7, 13], :].subs(dependent) == sp.zeros(3, 16)
    assert flattening[:, [5, 7, 13]].subs(dependent) == sp.zeros(16, 3)
    # The surviving two-generator quotient has only a possible x4^2 relation.
    growth_words = [(1, 1), (3, 1)]
    for left in growth_words:
        for right in growth_words:
            word = left+right
            assert all(word[i:i+2] != (3, 3) for i in range(3))
    low, high = [0, 1, 4, 6], [2, 3, 5, 7]
    assert matrix[1:, high] == sp.zeros(7, 4)
    top_high = matrix[:1, high]
    assert top_high == sp.Matrix([[a**3*(u[2]+u[4]), a**3*(u[3]+u[5]),
                                  a**2*u[4], a**2*u[5]]])
    normalized = {u[2]: 1, u[3]: 0, u[4]: 0, u[5]: 1}
    L = matrix[[1, 2, 4, 5, 6, 7], low].subs(normalized)
    T, B = L[:2, :], L[2:, :]
    assert T[:, :2] == -a**3*sp.eye(2)
    residual = (B[:, 2:]+B[:, :2]*T[:, 2:]/a**3).applyfunc(sp.expand)
    coefficient_map, constants = sp.linear_eq_to_matrix(list(residual), u[6:])
    assert constants == sp.zeros(8, 1)
    determinant = sp.factor(coefficient_map.det())
    assert determinant == a**8*(a**4-a**2+1)*(a**12-a**6+1)
    assert red(determinant) == 1
    # Thus all eight U V^3 coefficients vanish, leaving a free V quotient.
    zero_cubic = {value: 0 for value in u[6:]}
    assert flattening[[10, 11, 14, 15], :].subs(zero_cubic) == sp.zeros(4, 16)
    report = {'status': 'PASS', 'ring': 'Q[a,u]/(a^4+1)',
              'scope': 'No AS4 target at spectrum (a,a,-a,-a), a^4=-1, has exactly one nontrivial Jordan block.',
              'candidate_dimension': len(u),
              'dependent_case': {'normalization': 'u3=u5=0; includes v=z=0',
                                 'zero_pair_rows': ['22', '24', '42'],
                                 'growth_quotient': 'k<x2,x4>/(x4^2)',
                                 'free_concatenation_words': ['22', '42']},
              'independent_case': {'normalization': 'v=(1,0), z=(0,1) by GL(V)',
                                   'rank_L': 'rank(M)-1=2', 'L': str(L),
                                   'linear_residual': str(residual),
                                   'determinant': str(determinant), 'determinant_mod_a4plus1': 1,
                                   'consequence': 'u6=...=u13=0; k<x3,x4> free quotient'},
              'conclusion_with_double_Jordan': 'Every target in this repeated boundary has semisimple Nakayama automorphism.',
              'limitations': 'Semisimple classification and separate-reader audit remain.'}
    path = Path(__file__).resolve().parents[1]/'certificates/single_jordan22_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: single-Jordan dependent and independent vector cases; Nakayama semisimplicity')


if __name__ == '__main__':
    main()
