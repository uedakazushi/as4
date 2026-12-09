"""The ruling on the rank-three quadric and the contained Klein line."""
import sympy as sp
from verify_moduli_nil22_retwists import theta_ranks


def main():
    s, z = sp.symbols("s z", nonzero=True)
    a, b, c, vertex = sp.eye(4).columnspace()
    p = a + 2*z*b + z**2*c
    q = vertex + s*(b + z*c)
    assert p == (a + z*(b - vertex/s)) + z*q/s
    assert sp.Matrix.hstack(a, b+vertex/s, b-vertex/s, c).det() != 0
    assert sp.Matrix.hstack(p, q).subs(s, 0) == sp.Matrix.hstack(p, vertex)
    x, y, u, v = a, b, c, vertex
    exterior = lambda h, k: h*k.T-k*h.T
    first, last = exterior(x, y), exterior(u, v)
    cross = exterior(x, v) + exterior(u, y)
    assert (exterior(x+s*u, y+s*v) - first - s*cross - s**2*last).applyfunc(sp.expand).is_zero_matrix

    ell = sp.Matrix([2, 3, 5, -10])
    coefficients = (2, 5, 7, 11)
    quadrics = [e*e.T + w*ell*ell.T for e, w in zip(sp.eye(4).columnspace(), coefficients)]
    alternating = [exterior(ell, e) for e in sp.ones(1, 4).nullspace()]
    all_relations = sp.Matrix.hstack(*(q.reshape(16, 1) for q in quadrics+alternating))
    relations = all_relations[:, all_relations.rref()[1]]
    assert theta_ranks(relations.to_DM().convert_to(sp.QQ)) == (44, 37)
    print("Cone ruling, tangent exterior pair and exact ranks (44,37) verified.")


if __name__ == "__main__":
    main()
