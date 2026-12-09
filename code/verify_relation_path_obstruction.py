"""Exact certificate excluding the D_full cubic chart by finite-dual squares.

The general five-letter path obstruction uses Koszulity and global dimension,
proved in RELATION_PATH_OBSTRUCTION.tex. No domain assumption is used.
"""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    a, u, w, F, M, _ = candidates(0, 0)
    values = {value: 0 for value in u[:16]}
    values[u[0]], values[u[15]] = 1, 1
    M = M.subs(values)
    r, s = sp.symbols('r:8'), sp.symbols('s:8')
    M = M.subs(dict(zip(u[16:], r+s)))
    rows, cols, other = [0, 3], [0, 3], [1, 2, 4, 5, 6, 7]
    T = M[rows, :]
    assert sp.factor(T[:, cols].det()) == a**6
    residual = M[4:, other]-M[4:, cols]*T[:, cols].inv()*T[:, other]
    scales = [a*a, a*a, a, a**3, a**3, a]
    actual = sp.Matrix(4, 6, lambda i, k: sp.cancel(residual[i, k]/scales[k]).subs(a*a, sp.I))
    L = sp.Matrix([[r[4], s[0], (sp.I+1)*r[0], s[0], r[1], sp.I*s[1]+s[4]],
                   [r[5], s[1], sp.I*r[2]+r[1], s[2], r[3], sp.I*s[3]+s[5]],
                   [r[6], s[2], sp.I*r[4]+r[2], s[4], r[5], sp.I*s[5]+s[6]],
                   [r[7], s[3], sp.I*r[6]+r[3], s[6], r[7], (sp.I+1)*s[7]]])
    assert (actual-L).applyfunc(sp.expand) == sp.zeros(4, 6)
    linear_map = sp.Matrix(list(L)).jacobian(r+s)
    assert linear_map.rank() == 16
    q, z = sp.symbols('q:4'), sp.symbols('z:6')
    q0, q1, q2, q3 = q
    X = sp.Matrix([[-sp.I*q0, sp.I*q1+q2, -sp.I*q0], [-q1, 0, q2],
                   [-sp.I*q2, q3, -q1], [-q3, 0, q3]])
    Y = sp.Matrix([[-q0, q0, 0], [q2, -q1, 0], [sp.I*q1, q2, -q0],
                   [q3, q3, sp.I*q1-q2]])
    equations = list(X*sp.Matrix([z[0], z[2], z[4]]))+list(Y*sp.Matrix([z[1], z[3], z[5]]))
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in equations])
    assert constraints.rank() == 8 and constraints*linear_map == sp.zeros(8, 16)
    minors = [sp.factor(B[list(indices), :].det()) for B in (X, Y) for indices in combinations(range(4), 3)]
    assert minors[3] == -q3*q3*(q1-q2)
    assert minors[4] == -q0*q0*(q1-q2)
    assert sp.expand(minors[2]+sp.I*q3*(2*q0*q3-q1*q1-q2*q2)) == 0
    assert sp.expand(minors[6]+q0*(2*q0*q3-q1*q1-q2*q2)) == 0
    restricted = [sp.expand(minors[k].subs({q0: 0, q3: 0})) for k in (0, 7)]
    # On the two remaining projective patches the combined rank conditions
    # are inconsistent; on q0=1 they are exactly the square conic.
    patch_reports = []
    expected = [[q1-q2, q2*q2-q3], [sp.Integer(1)], [sp.Integer(1)]]
    for first in range(3):
        substitution = {q[k]: 0 for k in range(first)} | {q[first]: 1}
        gb = sp.groebner([f.subs(substitution) for f in minors], *q[first+1:], domain=sp.QQ_I)
        target = sp.groebner(expected[first], *q[first+1:], domain=sp.QQ_I)
        assert gb == target
        patch_reports.append({'first_nonzero_Q': first, 'Groebner_basis': list(map(str, gb))})
    assert all(f.subs({q0: 0, q1: 0, q2: 0, q3: 1}) == 0 for f in minors)
    # The two exceptional possibilities produce explicit nonzero squares.
    left_zero, right_zero = {v: 0 for v in r}, {v: 0 for v in s}
    assert M[:, 0].subs(left_zero) == -a**3*sp.eye(8)[:, 0]
    assert M[:, 3].subs(right_zero) == -a**3*sp.eye(8)[:, 3]
    report = {'status': 'PASS', 'scope': 'D_full chart has a nonzero square relation for every rank-three candidate.',
              'field': 'Q(i) with i=a^2; conjugate coefficients for the other a^2 value',
              'residual': str(L), 'image_rank': 16, 'constraint_rank': 8,
              'C_X': str(X), 'C_Y': str(Y), 'all_three_by_three_minors': list(map(str, minors)),
              'combined_rank_projective_patches': patch_reports+[{'first_nonzero_Q': 3, 'point': '[0,0,0,1], a square'}],
              'B1_zero_square': '-a^3*x1^2 in R', 'B2_zero_square': '-a^3*x2^2 in R',
              'general_obstruction': 'A nonzero five-letter pure tensor with every adjacent pair in R contradicts (A!_5)*=0.',
              'remaining': 'D_line and all other cubic charts; rank (3,3), regularity, orbits and separate-reader audit.'}
    path = Path(__file__).resolve().parents[1]/'certificates/relation_path_obstruction_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: D_full exact residual, both rank-kernel cases and unavoidable square relations')


if __name__ == '__main__':
    main()
