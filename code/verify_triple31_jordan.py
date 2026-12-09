#!/usr/bin/env python3
"""Polynomial identities modulo the explicitly retained G^tensor3 f-f.

Every unipotent 3x3 matrix is conjugate to an upper unitriangular matrix.
The three independent entries below include both nontrivial Jordan types.
"""
import itertools
import json
from pathlib import Path

import sympy as s


def act(coeff, matrices):
    result = {}
    for word, value in coeff.items():
        choices = [[(j, M[j, i]) for j in range(M.rows) if M[j, i] != 0]
                   for i, M in zip(word, matrices)]
        for selected in itertools.product(*choices):
            out = tuple(x[0] for x in selected)
            result[out] = result.get(out, 0) + value*s.prod(x[1] for x in selected)
    return {word: s.expand(value) for word, value in result.items()}


def cyclic(coeff, nu):
    return act({word[-1:]+word[:-1]: value for word, value in coeff.items()},
               [nu, s.eye(4), s.eye(4), s.eye(4)])


def main():
    a = s.symbols('a', nonzero=True)
    h, j, k = s.symbols('h j k')
    G = s.Matrix([[1, h, j], [0, 1, k], [0, 0, 1]])
    D = a*G
    nu = s.diag(1, 1, 1, a**-3)
    nu[:3, :3] = D
    triples = list(itertools.product(range(3), repeat=3))
    f = dict(zip(triples, s.symbols('f0:27')))
    Gf = act(f, [G, G, G])
    residual = {word: s.expand(Gf[word]-f[word]) for word in triples}
    term = {(3,)+word: value for word, value in f.items()}
    w = {}
    for power in range(4):
        for word, value in term.items():
            w[word] = s.expand(w.get(word, 0)+(-1)**power*value)
        term = cyclic(term, nu)
    Tw = cyclic(w, nu)
    for word in itertools.product(range(4), repeat=4):
        error = -residual.get(word[1:], 0) if word[0] == 3 else 0
        assert s.expand(w.get(word, 0)+Tw.get(word, 0)-error) == 0

    pairs = list(itertools.product(range(3), repeat=2))
    R = s.Matrix(9, 3, lambda row, col: f[pairs[row]+(col,)])
    L = s.Matrix(9, 3, lambda row, col: f[(col,)+pairs[row]])
    ER = s.Matrix(9, 3, lambda row, col: residual[pairs[row]+(col,)])
    EL = s.Matrix(9, 3, lambda row, col: residual[(col,)+pairs[row]])
    order = pairs+[(i, 3) for i in range(3)]+[(3, i) for i in range(3)]+[(3, 3)]
    F = s.Matrix(16, 16, lambda row, col: w.get(order[row]+order[col], 0))
    target, error = s.zeros(16), s.zeros(16)
    target[:9, 9:15] = (-a**3*R).row_join(a**3*L*D.inv().T)
    target[9:15, :9] = (-D*R.T).col_join(L.T)
    error[:9, 9:15] = (-a**3*ER).row_join(a**3*EL*D.inv().T)
    assert (F-target-error).applyfunc(s.expand) == s.zeros(16)

    # All unipotent Jordan types occur on the commutative three-space.
    epsilon = {}
    for word in triples:
        if len(set(word)) < 3:
            epsilon[word] = 0
        else:
            inversions = sum(word[i] > word[j] for i in range(3) for j in range(i+1, 3))
            epsilon[word] = (-1)**inversions
    substitution = {f[word]: value for word, value in epsilon.items()}
    assert all(s.expand(value.subs(substitution)) == 0 for value in residual.values())
    wc = {word: s.expand(value.subs(substitution)) for word, value in w.items()}
    left_columns = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
    left = s.Matrix(4, 4, lambda row, col: wc.get((row,)+left_columns[col], 0))
    right_rows = [(3, 1, 2), (3, 0, 2), (3, 0, 1), (0, 1, 2)]
    right = s.Matrix(4, 4, lambda row, col: wc.get(right_rows[row]+(col,), 0))
    leftdet, rightdet = s.factor(left.det()), s.factor(right.det())
    assert leftdet in (a**9, -a**9)
    assert rightdet in (a**3, -a**3)
    for values, ranks in [({h:1,j:0,k:0}, (1,0)), ({h:1,j:0,k:1}, (2,1))]:
        N = G.subs(values)-s.eye(3)
        assert (N.rank(), (N*N).rank()) == ranks

    result = {
        'status': 'PASS',
        'scope': 'Nakayama semisimple part diag(a,a,a,a^-3), a^8 != 1; all Jordan types',
        'unipotent_matrix': '[[1,h,j],[0,1,k],[0,0,1]]',
        'tensor_variables': 27,
        'retained_equations': 'G^tensor3 f-f, all 27 coordinates',
        'cyclic_identity': '(1+T)w = -t tensor (G^tensor3 f-f)',
        'flattening_identity': 'F=target+explicit linear combinations of all retained equations',
        'ore_map': 'a G theta_B^-1',
        'commutative_base_outer_minors': [str(leftdet), str(rightdet)],
        'nontrivial_Jordan_examples': ['(2,1)', '(3)'],
        'limitations': 'Growth, homological descent and conjugacy statements are proved in TRIPLE31_JORDAN.tex; independent audit pending.'
    }
    path = Path(__file__).resolve().parents[1]/'certificates/triple31_jordan_certificate.json'
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: triple31 all Jordan types with explicit covariance residuals')


if __name__ == '__main__':
    main()
