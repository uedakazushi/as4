"""Native Segre line and polar-line realignments for a rank-two odd block."""

from itertools import combinations

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J, kron


def realign(cross):
    return sp.Matrix(4, 4, lambda ik, jl: -cross[2*(ik % 2) + jl//2, 2*(ik//2) + jl % 2])


def main():
    unit = sp.eye(4)
    e0, e1, e2, e3 = [unit.col(i) for i in range(4)]
    a, b, c, d = sp.symbols("a b c d")
    h = sp.Matrix([[a, b], [c, d]])

    def blocks(plane, polar):
        left, right = sp.Matrix.hstack(*plane), sp.Matrix.hstack(*polar)
        assert left.T * kron(J, J) * right == sp.zeros(2)
        return realign(left * h * right.T)

    secant = blocks((e0, e3), (e1, e2))
    for constraint, up, down in [({b: 0, c: 0}, (e0, e3), (e1, e2)),
                                 ({a: 0, d: 0}, (e1, e2), (e0, e3))]:
        sample = secant.subs(constraint)
        assert sp.Matrix.hstack(sample, *up).rank() == 2
        assert sp.Matrix.hstack(sample.T, *down).rank() == 2
    assert len([v for v in secant if v != 0]) == 4
    assert secant.det().factor() in (a*b*c*d, -a*b*c*d)

    tangent = blocks((e0, e1+e2), (e0, e1-e2))
    assert tangent == sp.Matrix([[-a, -b, -c, -d], [-c, -d, 0, 0], [b, 0, d, 0], [d, 0, 0, 0]])
    triples = tuple(combinations(range(4), 3))
    assert any(tangent[list(i), list(j)].det() in (d**3, -d**3) for i in triples for j in triples)
    special = tangent.subs(d, 0)
    assert sp.Matrix.hstack(special, e0).rank() == sp.Matrix.hstack(special.T, e0).rank() == 2
    for ruling in ((e0, e1), (e0, e2)):
        g = blocks(ruling, ruling)
        assert g.rank() == 1
        assert sp.Matrix.hstack(g, e0).rank() == 1 or sp.Matrix.hstack(g.T, e0).rank() == 1

    A = sp.Matrix(2, 2, sp.symbols("x:4"))
    B = sp.Matrix(2, 2, sp.symbols("y:4"))
    g = realign(A.reshape(4, 1) * B.reshape(4, 1).T)
    permutation = [0, 2, 1, 3]
    assert g == -kron(B, A)[:, permutation]
    print("PASS odd-two exclusion for either missing pure layer: all Segre lines, tangent minor, both rulings and rank-one realignment")


if __name__ == "__main__":
    main()
