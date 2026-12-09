"""Dimension of the two-plane short-shear locus with a (3,1) Möbius operator."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent
from verify_moduli_torus_0011_cy_mobius import relation_matrix, v
from verify_moduli_torus_0011_cy_parabolic import H, T, h, kron, p, un


def verify():
    nil = kron(T, H) + kron(H, T)
    mark = sp.diag(un(-h), un(h))
    graph = relation_matrix(sp.eye(4) + nil, kron(un(p), un(-1-p)))
    relations = kron(sp.eye(4), mark)*graph
    check_tangent('joint two-plane shear', relations, {p: 2, h: 3, v: 2},
                  (44, 43, 13, 3, 16), field=sp.QQ)


if __name__ == '__main__':
    verify()
