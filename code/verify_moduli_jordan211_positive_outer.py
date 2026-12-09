"""Exact scalar-positive J211 outer slices, ordinary relations and coalescence."""
import sympy as sp

from moduli_tangent import build_tangent_data, relation_matrix
from verify_quadruple31_quarter import coordinate_basis


def relations(A, B, U, V, f, g, j, epsilon=0):
    quarter = sp.Rational(1, 4)
    return relation_matrix([
        {(0,1):1,(1,0):-1,(0,0):-A-quarter,(2,2):f,(3,2):g,(3,3):j},
        {(0,2):1,(2,0):1}, {(0,3):1,(3,0):1},
        {(1,2):1,(2,1):1,(2,0):A+B-quarter,(3,0):V},
        {(1,3):1,(3,1):1,(2,0):-U,(3,0):A-B-quarter},
        {(2,3):1,(3,2):-1,(0,0):epsilon},
    ])


def gram_checks():
    basis, _ = coordinate_basis((2,1,1), 1)
    twist = sp.eye(4)
    twist[0,1] = -sp.Rational(1,4)
    second_slot = sp.kronecker_product(sp.eye(4), twist)
    A,B,U,V,f,g,j = sp.symbols("A B U V f g j")
    pivot = [1,2,3,6,7,11]
    for ep in (0,1):
        a0, f0, g0, j0 = (0,0,0,0) if ep else (A,f,g,j)
        coords = {0:ep,8:-a0,10:a0,13:1,14:-1,16:U,17:B,18:1,23:V,
                  28:f0,30:g0,31:j0}
        top = basis * sp.Matrix([coords.get(k,0) for k in range(basis.cols)])
        gram = second_slot * top.reshape(16,16)
        rel = relations(a0,B,U,V,f0,g0,j0,ep)
        assert rel[pivot,:] == sp.eye(6)
        assert (gram-rel*gram[pivot,:]).applyfunc(sp.expand).is_zero_matrix
        cols = [0,1,2,3,6,7] if ep else pivot
        assert sp.expand(gram[pivot,cols].det()) == (1 if ep else -1)

    rel = relations(A,B,1,V,0,1,0)
    point = {A:2,B:3,V:5}
    tangent = build_tangent_data(rel.subs(point),
                                 [rel.diff(z).subs(point) for z in (A,B,V)])
    derivatives = tangent["orbit"].row_join(tangent["parameters"])
    assert [tangent["mu"].rank(), tangent["theta"].rank(),
            tangent["orbit"].rank(), derivatives.rank()] == [44,42,14,17]
    assert (tangent["theta"]*derivatives).is_zero_matrix


def confluence_checks():
    e = sp.symbols("e")
    K = sp.Matrix(2,2,sp.symbols("k:4"))
    G = -sp.eye(2)+e*K/2
    S = G.inv()
    correction = ((S-G)/e).applyfunc(sp.cancel)
    assert G.subs(e,0) == S.subs(e,0) == -sp.eye(2)
    assert correction.subs(e,0) == -K
    assert (G*S).applyfunc(sp.cancel) == sp.eye(2)

    def unit(i, j):
        m = sp.zeros(4)
        m[i,j] = 1
        return m
    A = sp.symbols("A")
    for D, square in [
        (unit(0,3)-A*unit(3,1), -A*unit(0,1)),
        (unit(2,3)-unit(3,1)-unit(2,1)/2, -unit(2,1)),
        (-unit(0,2)+unit(0,3)/2+unit(2,3), -unit(0,3)),
    ]:
        assert D**2 == square and square != sp.zeros(4) and D**3 == sp.zeros(4)
        assert D*unit(0,1) == unit(0,1)*D


if __name__ == "__main__":
    gram_checks()
    confluence_checks()
    print("PASS all P coefficients, constant minors, 18-dimensional tangent, two-endpoint collision and three long chains")
