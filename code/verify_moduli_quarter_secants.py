"""Primitive fourth-root double eigenspaces, non-exchanged mixed secants."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from semisimple_fourth_root_two_planes import MIXED, PURE, X
from semisimple_fourth_root_two_planes_mixed_rank import mixed, z
from verify_moduli_nil22_retwists import theta_ranks


def relation(pure_block, mixed_block):
    columns = []
    for words, block, expected in ((PURE, pure_block, 4), (MIXED, mixed_block, 2)):
        rows = block.transpose().rref()[1]
        assert len(rows) == expected
        for j in rows:
            col = sp.zeros(16, 1)
            for word, value in zip(words, block.row(j)):
                col[4 * "abcd".index(word[0]) + "abcd".index(word[1])] = value
            columns.append(col)
    return sp.Matrix.hstack(*columns)


def blocks(parameter, pure):
    even, odd, _ = mixed(0, 0)
    coefficients = dict(zip([X[j] for j in (0, 1, 6, 29, 30, 31)], pure))
    return tuple(block.subs({**coefficients, z: parameter}).applyfunc(sp.cancel)
                 for block in (even, odd))


def resonant(sign, A, B, D):
    factor = 2 * sp.I / (B**2 - 2*A*D)
    return blocks(sign, (A, B, D, D*factor, B*factor, A*factor))


def check():
    for sign in (-1, 1):
        for a, b, d in [(1, 3, 1), (0, 1, 1), (0, 1, 0)]:
            rel = relation(*resonant(sign, a, b, d))
            ranks = theta_ranks(DomainMatrix.from_Matrix(rel).convert_to(sp.QQ_I))
            print("resonant", sign, (a, b, d), ranks)
            if a:
                assert ranks == (44, 44)
    s = sp.Symbol("s", nonzero=True)
    parameter = s**-2
    q = -sp.I*(parameter**2 + parameter**-2)/2
    even, odd = blocks(parameter, (1, 0, 1, q, 0, q))
    # Projectively scale the quartic top by s^4 after multiplying U by 1/s.
    weights = sp.diag(*([1]*4 + [s**2]*4))
    even = (weights*even*weights).applyfunc(sp.cancel)
    odd = (s**2*odd).applyfunc(sp.cancel)
    assert all(not x.as_numer_denom()[1].has(s) for x in [*even, *odd])
    boundary_even, boundary_odd = (m.subs(s, 0) for m in (even, odd))
    p, qvec = sp.Matrix([1, 0, 0, 1]), sp.Matrix([1, 0, 0, -1])
    assert boundary_odd[:4, :4] == sp.zeros(4)
    assert boundary_odd[:4, 4:] == p*qvec.T
    boundary = relation(boundary_even, boundary_odd)
    assert boundary.rank() == 6
    generic = relation(*(m.subs(s, 2) for m in (even, odd)))
    ranks = theta_ranks(DomainMatrix.from_Matrix(generic).convert_to(sp.QQ_I))
    assert ranks == (44, 44)
    print("nonresonant z=1/4", ranks, "and K=0 boundary checked")


if __name__ == "__main__":
    check()
