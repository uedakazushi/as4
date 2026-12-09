"""Exact alternating-line cubic coefficients and the square-zero obstruction."""
import sympy as sp

from verify_scalar_minus_ternary_one_square_projection import (
    L, M, N, a, b, c, d, e, g, m, n, projected_line_rows,
)


def equal(left, right):
    assert sp.cancel(left - right) == 0, (left, right)


def check():
    square, first, second = projected_line_rows()
    K, B, E = sp.symbols('K B E')
    branch = {g: 0, L: 2*n/a, M: K-m/a, N: K+m/a,
              b: B+m**2/a, e: E+m*n/a}

    def coefficient(row, word):
        return sp.sympify(row.get(word, 0)).subs(branch, simultaneous=True)

    expected_square = {'xxz': a*K, 'zxx': -a*K}
    for word in square.keys() | expected_square.keys():
        equal(coefficient(square, word), expected_square.get(word, 0))
    for word, left, right in [('xzz', 0, -(a*K**2+B)),
                              ('yxz', 2*a*K, 2*(K*n-E)),
                              ('yxx', -4*(K*n+E), -4*K*c)]:
        equal(coefficient(first, word), left)
        equal(coefficient(second, word), right)

    # Compare every normal word, including both ends of the commutator [x²,z].
    special = {B: -a*K**2, c: n**2/a-E**2/(a*K**2)}
    multiplier = (K*n-E)/(a*K)
    residual = {w: sp.cancel((coefficient(second, w)-multiplier*coefficient(first, w)).subs(special))
                for w in first.keys() | second.keys()}
    for word, coeff in residual.items():
        equal(coeff, {'xxz': residual['xxz'], 'zxx': -residual['xxz']}.get(word, 0))

    matrix = sp.Matrix([[a,m,n], [m,b,e], [n,e,c]]).subs(branch, simultaneous=True).subs(special)
    equal(matrix.det(), 0)
    equal(matrix[:2,:2].det(), -a**2*K**2)
    for row in (first, second):
        for word in row:
            equal(coefficient(row, word).subs({K: 0, B: 0, E: 0}), 0)

    # Expand (v+aKz+lambda*x)^2 in the kernel-adapted basis.
    scalar = sp.symbols('lambda')
    delta_x = {'xz': -a*(K-m/a)-m, 'zx': -a*(K+m/a)+m, 'xx': -a*d}
    theta_zz = a*(m**2/a-a*K**2)-m**2
    square_coeffs = {'xx': 1+scalar*delta_x['xx']+scalar**2,
                     'zz': theta_zz+(a*K)**2,
                     'xz': scalar*(delta_x['xz']+a*K),
                     'zx': scalar*(delta_x['zx']+a*K)}
    for word in ('xz', 'zx', 'zz'):
        equal(square_coeffs[word], 0)
    equal(square_coeffs['xx'], scalar**2-a*d*scalar+1)
    equal(square_coeffs['xx'].subs(d, 2/a), (scalar-1)**2)


if __name__ == '__main__':
    check()
    print('PASS alternating-line cubic ranks, singular block, and square-zero coefficients')
