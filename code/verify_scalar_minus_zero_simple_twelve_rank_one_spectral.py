"""An exact point at infinity and a modular minor obstruct a dense rank-one star."""
from itertools import combinations_with_replacement

import sympy as sp
from flint import nmod_mat

from verify_scalar_minus_zero_simple_one_binary import Q, SPECTRUM, W, Z, native_blocks


def blocks(roots):
    _, gram, mixed, curve = native_blocks(roots)
    star, triangle = (0, 1, 2), (5, 4, 3)
    p = sp.diag(*[1/mixed[i, j] for i, j in zip(star, triangle)])
    y = sp.Matrix([1/mixed[j, i] for i, j in zip(star, triangle)])
    h = gram.extract(star, triangle)
    m = curve.extract(triangle, star)
    b = gram.extract(triangle, triangle)
    return h, m, b, p*curve.extract(triangle, triangle)*p, p, y


def point_at_infinity():
    h, m, b, e, p, y = blocks(SPECTRUM)
    n = sp.ones(3, 1)
    q = sp.Matrix([(W-Z)/((W-1)*(Z-1)), -Z**2*(W-1)/((Z-W)*(Z-1)),
                   -W**2*(Z-1)/((Z-W)*(W-1))])
    h_values = {h[i, j]: q[j] for i in range(3) for j in range(3)}
    b_values = {b[i, j]: q[i]*q[j] for i in range(3) for j in range(3)}
    h, k, b, e = n*q.T, p*m.xreplace(h_values)*sp.diag(*y), q*q.T, e.xreplace(b_values)
    assert sp.cancel((q.T*y)[0]+1) == 0
    assert (n.T*k-y.T).applyfunc(sp.cancel) == sp.zeros(1, 3)
    tests = (n*n.T*e+h*k.T, h.T*k+b*y*y.T, h.T*e+b*k.T)
    assert all(mat.applyfunc(sp.cancel) == sp.zeros(3) for mat in tests)


def rank_in_test_fibre():
    h, m, b, e, p, y = blocks((0, 1, 3, 7))
    lam = sp.Symbol('k')
    variables = (*Q, lam)
    fixed = {}
    for i in range(3):
        j, l = [u for u in range(3) if u != i]
        r, s = p[j, j]*m[j, i].diff(h[i, j]), p[l, l]*m[l, i].diff(h[i, l])
        first, second = -lam-y[i]*h[i, i], lam-p[i, i]*m[i, i]
        det = y[j]*s-y[l]*r
        assert det
        fixed[h[i, j]] = (first*s-y[l]*second)/det
        fixed[h[i, l]] = (y[j]*second-first*r)/det
    h, k = h.xreplace(fixed), p*m.xreplace(fixed)*sp.diag(*y)
    top = sp.ones(3)*e+h*k.T-sp.eye(3)
    bottom = h.T*k+b*y*y.T-sp.eye(3)
    entries = sorted(b.free_symbols, key=str)
    matrix, rhs = sp.linear_eq_to_matrix(list(top[0, :])+list(bottom[:, 0]), entries)
    assert matrix.det() == sp.Rational(-5, 526848)
    triangle = dict(zip(entries, (matrix.inv()*rhs).applyfunc(sp.expand)))
    rows = []
    cols = {}
    for d in (0, 2, 4):
        for word in combinations_with_replacement(range(4), d):
            cols[tuple(word.count(i) for i in range(4))] = len(cols)
    for equations, multiples in ((list(top)+list(bottom), [()]+list(combinations_with_replacement(range(4), 2))),
                                  (list(h.T*e+b*k.T), [(j,) for j in range(4)])):
        for equation in equations:
            expr = sp.Poly(equation.xreplace(triangle), *variables)
            for word in multiples:
                row = {}
                for powers, c in expr.terms():
                    if c:
                        col = cols[tuple(powers[i]+word.count(i) for i in range(4))]
                        row[col] = int(c.p)*pow(int(c.q), -1, 32003) % 32003
                rows.append(row)
    matrix = nmod_mat(len(rows), len(cols), 32003)
    for i, row in enumerate(rows):
        for j, v in row.items():
            matrix[i, j] = v
    assert len(cols) == 46 and matrix.rank() == 45


def check():
    point_at_infinity()
    rank_in_test_fibre()
    print('PASS: a rank-one star imposes a nonzero spectral polynomial.')


if __name__ == '__main__':
    check()
