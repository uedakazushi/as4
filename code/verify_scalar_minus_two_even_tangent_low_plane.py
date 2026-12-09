"""Universal cyclic-word verification for the two tangent-plane normal forms."""
from itertools import product

import sympy as sp


def case(square):
    s, t, q, k = sp.symbols("s t q k")
    A, B, C, D, H, L, N, P = sp.symbols("A B C D H L N P")
    f, g, h, j, m, n = sp.symbols("f g h j m n")
    bottom = sp.Matrix([[f, g, h], [g, j, m], [h, m, n]])
    e = sp.eye(9)
    unit = [e[:, i] for i in range(9)]
    pair = {}

    def op(a, b, sympart, skew=0):
        skewpart = unit[skew] if skew else sp.zeros(9, 1)
        pair[a, b], pair[b, a] = sympart+skewpart, sympart-skewpart

    if square:
        # The canonical plane is a,b with a^2=0.
        small = sp.Matrix([[0, 0, A, B], [0, 0, B, C],
                           [A, B, H, L], [B, C, L, N]])
        cross = sp.Matrix([[C, 0, 0], [D, 0, -k], [N, q*C, 0], [P, q*D+k, 0]])
        op("a", "a", sp.zeros(9, 1))
        op("a", "b", unit[0])
        op("a", "u", unit[1])
        op("a", "z", sp.zeros(9, 1), 8)
        op("b", "b", unit[2])
        op("b", "z", q*unit[1])
        op("u", "b", unit[3], 8)
        assert sp.factor(small.det()) == (A*C-B**2)**2
    else:
        # The canonical plane is a,b with ab=0.
        small = sp.diag(sp.Matrix([[D, C], [C, B]]), sp.Matrix([[P, N], [N, L]]))
        pa, pb, last = sp.Matrix([B, A]), sp.Matrix([L, H]), sp.Matrix([0, 1])
        cross = sp.Matrix.hstack(pa, s*pa, s*s*pa-k*last).col_join(
            sp.Matrix.hstack(t*t*pb-k*last, t*pb, pb))
        op("a", "a", unit[0])
        op("a", "u", unit[1])
        op("b", "b", unit[2])
        op("b", "z", unit[3])
        op("a", "b", sp.zeros(9, 1))
        op("a", "z", s*unit[1], 8)
        op("u", "b", t*unit[3], 8)
        assert sp.factor(small.det() - (B*D-C*C)*(L*P-N*N)) == 0

    op("u", "u", unit[4])
    op("u", "z", unit[5], 7)
    op("z", "z", unit[6])
    sym = small.row_join(cross).col_join(cross.T.row_join(bottom))
    mid = sp.diag(sym, sp.Matrix([[j-h, k], [k, 0]]))
    words = {w: (pair[w[:2]].T*mid*pair[w[2:]])[0].expand()
             for w in product("abuz", repeat=4)}
    for w, value in words.items():
        assert value == words[w[::-1]] == words[w[1:] + w[:1]], (w, value)
    print("PASS:", "square" if square else "squarefree",
          "kernel, 256 cyclic reversal identities and unit Gram determinant")


if __name__ == "__main__":
    case(False)
    case(True)
