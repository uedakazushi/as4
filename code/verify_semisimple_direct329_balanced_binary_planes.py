"""Exact cyclic blocks for the two families at each binary hyperplane sign."""

import sympy as sp


def zero(matrix):
    assert matrix.applyfunc(sp.cancel) == sp.zeros(*matrix.shape)


def verify():
    identity = sp.eye(2)
    alt = sp.Matrix([[0, 1], [-1, 0]])
    h = sp.Symbol('h', nonzero=True)
    for eps in (1, -1):
        for L, H in [(sp.diag(1,-1), sp.diag(h,eps/h)), (sp.diag(sp.I,-sp.I), sp.Matrix([[0,1],[-eps,0]]))]:
            J = L*H
            Q = H.inv()*alt
            assert H.det() == eps and L.trace() == 0
            zero(J**2-H**2)
            zero(J**2+eps*Q.T*Q.inv())
            zero(L*H*L-H)
            for xi, graph, coefficient in [(eps,J,Q), (-eps,H,-Q)]:
                sigma = eps*xi
                K = -sigma*graph.inv()*coefficient.T
                zero(K.T-sigma*K)
                zero(graph*coefficient*graph.T+xi*coefficient)
                native = K.row_join(-eps*coefficient.T).col_join((-xi*coefficient).row_join(-xi*K))
                inclusion = (-graph).col_join(identity)
                zero(native-inclusion*(-xi*K)*inclusion.T)
                assert sp.cancel(K.det()) != 0
    print('PASS balanced binary hyperplanes: graph, quartic blocks and both signs in the one-parameter and isolated families')


if __name__ == '__main__':
    verify()
