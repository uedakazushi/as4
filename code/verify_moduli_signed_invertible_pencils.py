"""Signed involution. Exact secant tangent bound and smoothing of the tangent pencil."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_semisimple_direct339_separated_mixed_full_planes import cyclic_defects, data
from verify_semisimple_direct345_mixed_rank_two_pencils import adjacent
from verify_semisimple_direct345_secant_axis import relations
from verify_semisimple_direct345_tangent_filtration_obstruction import build_relations


def put(matrix, rows, cols, block):
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            matrix[row,col] = block[i,j]


def verify():
    a, b, v, l, m = sp.symbols("a b v l m")
    tangent_a = (b**2 + 1)/(2*b)
    e0, e1, e2, e3 = [sp.eye(4)[:, j] for j in range(4)]
    e = (e0 + v*e3).row_join(e1 + e2)
    ep = (e0 - v*e3).row_join(e1 - e2)
    h = sp.diag(-1, 1)
    j = sp.Matrix([[0, 1], [-1, 0]])
    f, _ = data(a, 0, b, sp.eye(2))
    g = adjacent(e, ep, h)
    equation = v**2*a**2 - 2*(v**2+v+1)*a*b + b**2 + v**2 + 1
    assert cyclic_defects(g.T*f.adjugate()*g) == {0, sp.factor(2*equation), sp.factor(-2*equation)}
    assert equation.subs(v, 0).subs(a, tangent_a).expand() == 0
    assert equation.diff(a).subs(v, 0) == -2*b
    assert sp.factor(g.det()) == -(v-1)**2*(v+1)**2
    assert sp.factor(f.det().subs(a, tangent_a)) == -2*b**2-1
    assert (e*sp.Matrix([l,m])).reshape(2,2).det() == v*l**2-m**2

    # Check all cyclic mixed words. The two block rows span the actual relations.
    quartic = sp.zeros(16)
    even = [0,1,4,5,10,11,14,15]
    odd = [2,3,6,7,8,12,9,13]
    put(quartic, even[:4], even[:4], f)
    put(quartic, even[:4], even[4:], g)
    put(quartic, even[4:], even[:4], g.T)
    cross = e*h*ep.T
    put(quartic, odd, odd, (e*j*e.T).row_join(cross).col_join(
        (-cross.T).row_join(-ep*j*ep.T)))
    basis = (e*j).col_join(-ep*h.T)
    assert quartic[odd,odd] == basis * e.T.row_join(-j*h*ep.T)
    for i,k,s,t in product(range(4), repeat=4):
        assert quartic[4*i+k,4*s+t] == (-1 if t < 2 else 1)*quartic[4*t+i,4*k+s]
    family = sp.zeros(16,6)
    put(family, even, range(4), f.col_join(g.T))
    put(family, odd, [4,5], basis)
    parameter, tangent = build_relations()
    assert family.subs({v: 0, a: tangent_a}) == tangent.subs(parameter,b)
    for r in [relations(1,sp.Rational(5,2),6), tangent.subs(parameter,2)]:
        assert theta_ranks(DomainMatrix.from_Matrix(r).convert_to(sp.QQ)) == (44,43)
    print("PASS signed invertible pencils: both rational ranks (44,43), all mixed cyclic words and tangent smoothing")


if __name__ == "__main__":
    verify()
