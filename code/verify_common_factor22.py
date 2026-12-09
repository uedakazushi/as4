"""Exact exclusion of the full common-right-factor cubic chart.

The proof uses all projective relation patches, then five explicit cubic
syzygies. Opposite algebras give the common-left-factor full chart as well.
"""
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    a, u, w, F, M, _ = candidates(0, 0)
    b, q, z = sp.symbols('b:16'), sp.symbols('q:4'), sp.symbols('z:6')
    r, h, beta = sp.symbols('r h beta')
    domain = sp.QQ_I.frac_field(*b, r, h, beta)

    def red(value):
        n, d = sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d, a*a-sp.I, a, domain=domain),
                                a*a-sp.I, a, domain=domain))

    values = {v: 0 for v in u[:16]}
    values[u[0]], values[u[9]] = 1, 1
    values.update(dict(zip(u[16:], b)))
    mc = M.subs(values)
    root = Path(__file__).resolve().parents[1]
    chart = next(c for c in json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
                 ['all_sixteen_B_coefficients_retained'] if c['name'] == 'L_infinity_full')
    rows, cols, other = chart['pivot_rows'], chart['pivot_columns'], chart['remaining_columns']
    top = mc[rows, :]
    residual = mc[4:, other]-mc[4:, cols]*top[:, cols].inv()*top[:, other]
    L = sp.Matrix(4, 6, lambda i, j: red(residual[i, j]/a**(2 if other[j] < 4 else 3)))
    assert (L-sp.sympify(chart['rank_one_residual'], locals={'Matrix': sp.Matrix, 'I': sp.I, **{str(v): v for v in b}})).applyfunc(sp.expand) == sp.zeros(4, 6)
    linear_map = sp.Matrix(list(L)).jacobian(b)
    assert linear_map.rank() == 16
    q0, q1, q2, q3 = q
    C = sp.Matrix([[-q0, 0, 0, q0, 0, 0],
                   [q1, 0, (1-sp.I)*q0/2, 0, 0, -q0],
                   [q2, 0, 0, -q1, 0, 0],
                   [0, -q0, 0, q2, 0, 0],
                   [0, -q1, sp.I*q1, 0, -q0, q2],
                   [q3, 0, 0, 0, -sp.I*q0, -q1],
                   [0, -q2, 0, q3, 0, 0],
                   [0, -q3, 0, 0, sp.I*q1, q3]])
    equations = list(C*sp.Matrix(z))
    constraints = sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in equations])
    assert constraints.rank() == 8 and (constraints*linear_map).applyfunc(sp.expand) == sp.zeros(8, 16)
    minors = [sp.factor(C[list(rs), :].det()) for rs in combinations(range(8), 6)]
    expected = [[(q1-q2)**2, (q1-q2)*(q2*q2-q3), (q2*q2-q3)**2], [q2], []]
    patch_reports = []
    for i in range(3):
        substitution = {q[k]: 0 for k in range(i)} | {q[i]: 1}
        gb = sp.groebner([f.subs(substitution) for f in minors], *q[i+1:], domain=sp.QQ_I, order='lex')
        reference = sp.groebner(expected[i], *q[i+1:], domain=sp.QQ_I, order='lex')
        assert list(gb) == list(reference)
        patch_reports.append({'first_nonzero_coordinate': i, 'reduced_lex_basis': list(map(str, gb))})
    # The omitted fourth projective patch is Q=Z^2, excluded by the path lemma.
    P = sp.eye(4)
    P[0, 1], P[3, 2] = beta, -beta
    av = {v: 0 for v in u}; av[u[0]], av[u[9]] = 1, 1
    wa = w.subs(av)
    assert (sp.kronecker_product(P, P, P, P)*wa-wa).applyfunc(sp.expand) == sp.zeros(256, 1)
    branches = []
    for name, Q, Z, coefficients in [
        ('SZ', [0, 1, 0, 0], [0, r, -sp.I*r, 0, 0, 0],
         [0, 0, -sp.I*r, 0, r, 0, 0, 0, 0, 0, 0, 0, 0, r, 0, 0]),
        ('ZS', [0, 0, 1, 0], [0, 0, r, 0, h, 0],
         [0, 0, 0, 0, r, h, 0, 0]+[0]*8),
    ]:
        kernel = C.subs(dict(zip(q, Q))).nullspace()
        assert len(kernel) == (1 if name == 'SZ' else 2)
        assert C.subs(dict(zip(q, Q)))*sp.Matrix(Z) == sp.zeros(8, 1)
        replacement = dict(zip(b, coefficients))
        assert (L.subs(replacement)-sp.Matrix(Q)*sp.Matrix([Z])).applyfunc(sp.expand) == sp.zeros(4, 6)
        if name == 'ZS':
            assert (mc[:, 0].subs(replacement)+a**3*sp.eye(8)[:, 0]).applyfunc(red) == sp.zeros(8, 1)
        else:
            regular_branch = replacement
        branches.append({'Q': name, 'Z': list(map(str, Z)), 'B': list(map(str, coefficients))})

    # After r != 0 and simultaneous rescaling of S,Z, six relations at r=1.
    terms = [{(0, 0): 1, (3, 2): a}, {(1, 0): a, (2, 2): -1}, {(2, 3): 1},
             {(0, 2): a, (2, 0): -1, (3, 1): -1}, {(0, 3): 1}, {(1, 3): a, (2, 0): 1}]
    R = sp.Matrix(16, 6, lambda i, j: terms[j].get(divmod(i, 4), 0))
    pivot = list(R.T.rref()[1])
    determinant = red(R[pivot, :].det())
    assert determinant != 0 and determinant.free_symbols <= {a}
    fc = F.subs(values).subs(regular_branch).subs(r, 1).applyfunc(red)
    assert (fc-R*R[pivot, :].inv()*fc[pivot, :]).applyfunc(red) == sp.zeros(16)
    cubic = sp.zeros(64, 48)
    for i, j, k in product(range(4), repeat=3):
        for ell in range(6):
            cubic[16*i+4*j+k, 4*ell+k] = R[4*i+j, ell]
            cubic[16*i+4*j+k, 24+6*i+ell] = -R[4*j+k, ell]
    # Entries (relation, letter, coefficient) and (letter, relation, coefficient).
    syzygies = [
        ([(1, 3, 1)], [(1, 4, a), (2, 2, -1)]),
        ([(1, 0, 1), (2, 1, -1), (5, 2, a)], [(1, 0, a), (2, 3, 1)]),
        ([(0, 2, -1), (2, 2, a**3), (3, 0, -a*a), (4, 1, -a**3)],
         [(0, 3, a**3), (2, 0, a*a), (3, 1, a)]),
        ([(0, 3, 1)], [(0, 4, 1), (3, 2, a)]),
        ([(0, 0, 1), (3, 3, -a*a), (4, 2, a)],
         [(0, 0, 1), (0, 2, -a**3), (2, 4, a*a), (3, 5, a)]),
    ]
    N = sp.zeros(48, 5)
    for col, (left, right) in enumerate(syzygies):
        for ell, k, value in left:
            N[4*ell+k, col] = value
        for k, ell, value in right:
            N[24+6*k+ell, col] = value
    rem4 = lambda value: sp.rem(sp.expand(value), a**4+1, a)
    assert (cubic*N).applyfunc(rem4) == sp.zeros(64, 5)
    independence_rows = [0, 2, 3, 4, 7]
    assert N[independence_rows, :].det() == 1
    report = {'status': 'PASS', 'scope': 'L_infinity_full and, by opposite algebras, L_full at t=0 are excluded.',
              'residual': str(L), 'constraint_matrix': str(C), 'linear_map_rank': 16,
              'projective_patches': patch_reports, 'remaining_patch': 'Q=Z^2: forbidden square relation',
              'branches': branches, 'SZ_relations_matrix': str(R), 'relation_minor': str(determinant),
              'five_syzygies': str(N), 'independence_minor_rows': independence_rows,
              'independence_determinant': '1', 'Hilbert_obstruction': 'dim A_3 >= 64-(48-5)=21 > 20',
              'field': 'Residual calculation over Q(i), a^2=i; conjugation covers a^2=-i. Syzygies directly modulo a^4+1.',
              'remaining': 'Line cubic cases, other projection charts, global coverage and separate-reader audit.'}
    (root/'certificates/common_factor22_certificate.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: full common-factor charts excluded by all relation patches and five independent cubic syzygies')


if __name__ == '__main__':
    main()
