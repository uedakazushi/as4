"""One-step twists of the nilpotent (2,2) stratum and the secant dominance minor."""
import sympy as sp


def relation_matrices(P, Q, S, T, L, xi):
    def word(i, j):
        matrix = sp.zeros(4)
        matrix[i, j] = 1
        return matrix

    a, b, c, d = range(4)
    return [
        word(c, c) - P*word(a, a), word(d, d) - Q*word(b, b),
        word(a, c) - word(c, a) - S*word(b, b),
        word(b, d) - word(d, b) - T*word(a, a),
        word(b, a) + xi*word(a, b),
        2*(word(d, a) - xi*word(a, d) + xi*word(c, b) - word(b, c)) + L*word(a, b),
    ]


def twist_check():
    P, Q, S, T, L = sp.symbols("P Q S T L")
    relations = relation_matrices(P, Q, S, T, L, sp.I)
    target = relation_matrices(P, Q, -S, -T, -L, -sp.I)
    sign = sp.diag(1, -1, 1, -1)
    for row, image, scale in zip(relations, target, (1, -1, 1, -1, 1, 1), strict=True):
        assert row*sign == scale*image
    # r=±i only occurs for L=0. A=<a,c> and B=<b,d>.
    for r in [sp.I, -sp.I]:
        inverse = sp.diag(1, 1/r, -1, -1/r)
        rows = [M.subs(L, 0)*inverse for M in relations]
        for M in rows[:4]:
            assert M == M.T and all(M[i,j] == 0 for i in (0,2) for j in (1,3))
        for M in rows[4:]:
            assert M.T == (sp.I/r)*M
            assert all(M.extract(block, block).is_zero_matrix for block in [(0,2), (1,3)])


def special_twist_dimensions():
    from moduli_tangent import build_tangent_data
    from sympy.polys.matrices import DomainMatrix

    P, Q, S, T = sp.symbols("P Q S T")
    point = {P:sp.Rational(2,5), Q:sp.Rational(3,7), S:-1, T:sp.Rational(-2,3)}
    field = sp.QQ.algebraic_field(sp.I)
    for r in (sp.I, -sp.I):
        inverse = sp.diag(1, 1/r, -1, -1/r)
        rows = relation_matrices(P,Q,S,T,0,sp.I)
        relation = sp.Matrix.hstack(*[(row*inverse).reshape(16,1) for row in rows])
        data = build_tangent_data(relation.subs(point),
                                  [relation.diff(v).subs(point) for v in point],
                                  coefficient_domain=field)
        matrices = [data[k] for k in ("mu","theta","orbit","parameters")]
        matrices.append(data["orbit"].row_join(data["parameters"]))
        assert [DomainMatrix.from_Matrix(m).convert_to(field).rank() for m in matrices] == [44,36,15,4,17]


def secant_dominance():
    t, u = sp.symbols("t u")
    row = sp.Matrix([[1, t, t*t, u, u*t, u*t*t]])
    points = [dict(zip((t, u), p)) for p in [(1,2), (2,3), (3,5), (4,7)]]
    matrix = sp.Matrix.vstack(*(row.subs(p) for p in points))
    kernel = sp.Matrix([[-1,3,-2,-1,1,0], [-37,30,-17,11,0,1]]).T
    assert matrix.rank() == 4 and kernel.rank() == 2 and (matrix*kernel).is_zero_matrix
    differential = sp.Matrix.vstack(row.diff(t), row.diff(u))*kernel
    assert [differential.subs(p).det() for p in points] == [12, -4, 4, -12]


if __name__ == "__main__":
    twist_check()
    secant_dominance()
    special_twist_dimensions()
    print("PASS: full ordinary automorphism twist table and four secant-source tangent minors")
