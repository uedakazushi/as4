"""Koszul filtration of the apolar algebra on the exceptional diagonal line."""

from itertools import combinations, product

import sympy as sp

from verify_scalar_minus_one_odd_star_graph_binary_invertible import dimensions
from verify_scalar_minus_one_odd_star_graph_invertible_orbits import cyclic_tensor

a, g = sp.symbols('a g', nonzero=True)
letters = 'xyzt'
words = [u+v for u, v in product(letters, repeat=2)]


def relations(g):
    return [
        {'xy':1, 'zt':-1}, {'xz':1, 'zx':-1, 'zt':g, 'tz':-g},
        {'xt':1, 'tx':1, 'yz':1, 'zy':-1}, {'yx':1, 'tz':1},
        {'yy':1, 'yz':-1, 'zy':1, 'zz':1, 'tt':1-g},
        {'yt':1, 'ty':1, 'zt':1, 'tz':-1}]


def check_tensor():
    tensor = cyclic_tensor(0, 0, 1, 0, sp.eye(2), 1-g, 0, g)
    rows = sp.Matrix([[r.get(w, 0) for r in relations(g)] for w in words])
    indices = [words.index(w) for w in ('xy', 'xz', 'xt', 'yx', 'yy', 'yt')]
    assert rows[indices, :] == sp.eye(6)
    assert (rows*tensor[indices, :] - tensor).applyfunc(sp.expand).is_zero_matrix
    assert dimensions(relations(0), [g], 4) == [1, 4, 10, 20, 36]


def uniform_rank(M, rank):
    """Maximal minors generate the unit ideal after inverting a(a-1)(a+1)."""
    assert M.rank() == rank
    residual = sp.S.Zero
    for cols in combinations(range(M.cols), rank):
        for rows in combinations(range(M.rows), rank):
            minor = sp.cancel(M.extract(rows, cols).det()).as_numer_denom()[0]
            if not minor:
                continue
            residual = sp.gcd(residual, minor)
            for unit in (a, a-1, a+1):
                while sp.rem(residual, unit, a) == 0:
                    residual = sp.div(residual, unit, a)[0]
            if not residual.has(a):
                return
    raise AssertionError((rank, residual))


def filtration():
    x, y, z, t = sp.eye(4).columnspace()
    rel = [sp.Matrix(4, 4, [r.get(w, 0) for w in words])
           for r in relations(1-1/a**2)]
    def left(v):
        return sp.Matrix.vstack(*(v.T*M for M in rel))
    def products(S):
        return sp.Matrix.hstack(*(left(v) for v in S))

    lp, lm = y+a*t, y-a*t
    for first, second in ((x,x), (lp,lm), (lm,lp)):
        uniform_rank(left(first), 3)
        right = sp.Matrix.vstack(*(second.T*M.T for M in rel))
        uniform_rank(right, 3)
        assert (left(first)*second).applyfunc(sp.cancel).is_zero_matrix

    planes = [(x,z), (x,y-z), (lp,t), (lp,x/a+y+z)]
    planes_next = planes[1:] + planes[:1]
    for (line, added), successor in zip(planes, planes_next):
        uniform_rank(products((line, added)), 5)
        # The successor's two products are inside line*D1 for all a.
        assert left(line).row_join(left(added)*sp.Matrix.hstack(*successor)).rank() == 3
        # The two generators have no common left annihilator.
        right = sp.Matrix.vstack(*(v.T*M.T for v in (line,added) for M in rel))
        uniform_rank(right, 4)

    H, K = (x,z,y), (lp,t,z)
    for flag, successor in ((H,K), (K,H)):
        small = products(flag[:2])
        uniform_rank(products(flag), 6)
        assert small.row_join(left(flag[2])*sp.Matrix.hstack(*successor)).rank() == 5


if __name__ == '__main__':
    check_tensor()
    filtration()
    print('PASS native six relations, excluded quartic and Koszul filtration at every other point')
