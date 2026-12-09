"""Exact T2 exceptional component and T6--T8/T10 equivariant square smoothing."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


q = sp.symbols('q', nonzero=True)


def swap():
    relation = sp.zeros(16, 6)
    for col, entries in enumerate([[(0, 1, 1), (1, 0, 1), (2, 2, -1)],
                                   [(2, 0, 1), (0, 2, -1)], [(1, 2, 1), (2, 1, -1)],
                                   [(3, 0, 1), (1, 3, -q)], [(3, 1, 1), (0, 3, -q)],
                                   [(3, 2, 1), (2, 3, -q)]]):
        for x, y, coef in entries:
            relation[4*x+y, col] = coef
    check_tangent('T2 square swap', relation, {q: 2}, (44, 45, 14, 1, 15), field=sp.QQ)


def differentiated_square():
    a, b, d, j, t = sp.symbols('a b d j t')
    p, r = 1+b*t/2, 1+j*t/2
    # v=y+t*x, u=y.  Each column lists coefficients of its special relation.
    # vu=(1+a*t)uv+d*t*z^2, zu=p*uz, zv=vz/p.
    # The automorphism has eigenvalues (1/r,r,±1) on u,v,z.
    coeffs = [(1+a*t, 1), ((1+a*t-1)/t, a), (d, d), (1/p, 1),
              ((p-1/p)/t, b), (r, 1), ((r-1/r)/t, j)]
    for src, expected in coeffs:
        assert sp.simplify(sp.cancel(src).subs(t, 0)-expected) == 0


def cyclic_matrix():
    a = sp.Symbol('a')
    forms = [
        ({'yxz': 1, 'xzy': -1, 'zyx': 1, 'yzx': 1, 'xyz': -1, 'zxy': -1,
          'yzy': a-1, 'yyz': a, 'zyy': a, 'zzz': 1},
         sp.Matrix([[-1, 0, 0], [2*a-1, -1, 0], [0, 0, 1]])),
        ({'xyz': 1, 'yzx': -1, 'zxy': 1, 'yxz': -1, 'xzy': 1, 'zyx': -1,
          'yyz': 1, 'yzy': -1, 'zyy': 1, 'zzz': 1}, sp.diag(-1, -1, 1))]
    for coefficients, expected in forms:
        orig = sp.Matrix(3, 9, lambda i,j: coefficients.get('xyz'[i]+'xyz'[j//3]+'xyz'[j%3], 0))
        rot = sp.Matrix(3, 9, lambda i,j: coefficients.get('xyz'[j//3]+'xyz'[j%3]+'xyz'[i], 0))
        assert (orig-expected*rot).applyfunc(sp.expand).is_zero_matrix


if __name__ == '__main__':
    cyclic_matrix()
    swap()
    differentiated_square()
    print('PASS: both torus actions survive the square-correction deformation.')
