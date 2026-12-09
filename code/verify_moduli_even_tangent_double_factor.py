"""All-coefficient collision of the two factors of a Klein tangent-plane relation."""
from itertools import product

import sympy as sp

from verify_moduli_cy_external_components import check_tangent


A, B, C, D, F0, F1, F2, F3, q, kap = sp.symbols('A B C D F0 F1 F2 F3 q kap')
e = sp.symbols('e')


def gram(parameter):
    t = parameter**2
    cross = sp.Matrix([[A, B], [B, C]])
    lower = sp.Matrix([[F0, F1], [F1, F2]])
    first = (t*lower).row_join(cross).col_join(cross.row_join(lower))
    mixed = sp.Matrix([
        [C,  t*q*F2,    t*q*q*C],
        [D,  t*q*F3,    t*q*q*D+(t*q-1)*kap],
        [F2, q*C,       t*q*q*F2],
        [F3, q*D+kap,   t*q*q*F3],
    ])
    return first, mixed


def pairs(parameter):
    eye = sp.eye(9)
    basis = [eye[:, j] for j in range(9)]
    terms = {}
    def pair(i, j, sym, skew=None):
        extra = basis[skew] if skew is not None else sp.zeros(9, 1)
        terms[i, j], terms[j, i] = sym+extra, sym-extra
    pair(0, 0, parameter**2*basis[2])
    pair(0, 1, basis[0])
    pair(0, 2, basis[1])
    pair(0, 3, parameter**2*q*basis[3], 8)
    pair(1, 1, basis[2])
    pair(1, 3, q*basis[1])
    pair(2, 1, basis[3], 8)
    pair(2, 2, basis[4])
    pair(2, 3, basis[5], 7)
    pair(3, 3, basis[6])
    return sp.Matrix.hstack(*(terms[i, j] for i, j in product(range(4), repeat=2))).T


def identities():
    leading, mixed = gram(e)
    a, b, c, d, h, f = sp.symbols('m0:6')
    lower = sp.Matrix([[a,b,c],[b,d,h],[c,h,f]])
    symmetric = leading.row_join(mixed).col_join(mixed.T.row_join(lower))
    form = sp.diag(symmetric, sp.Matrix([[d-c, kap], [kap, 0]]))
    multiplication = pairs(e)
    quartic = multiplication*form*multiplication.T
    for i, j, k, l in product(range(4), repeat=4):
        entry = quartic[4*i+j, 4*k+l]
        assert sp.expand(entry-quartic[4*j+k, 4*l+i]) == 0
        assert sp.expand(entry-quartic[4*l+k, 4*j+i]) == 0
    split = sp.eye(2)
    left = split.col_join(e*split)
    right = split.col_join(-e*split)
    assert (left.T*leading*right).applyfunc(sp.expand).is_zero_matrix
    assert sp.factor(gram(0)[0].det()) == (A*C-B**2)**2
    print('All 256 cyclic and reversal identities, orthogonal splitting and special determinant.')


def sample():
    leading, mixed = gram(0)
    vectors = sp.eye(4).row_join((leading.inv()*mixed).applyfunc(sp.factor))
    reduction = sp.diag(vectors, sp.eye(2))
    graph = pairs(0)*reduction.T
    point = dict(zip((A, B, C, D, F0, F1, F2, F3, q, kap),
                     (2, 3, 7, 5, 11, 13, 17, 19, 23, 29)))
    check_tangent('double factor', graph, point, (44, 37, 15, 9, 20), field=sp.QQ)


if __name__ == '__main__':
    identities()
    sample()
