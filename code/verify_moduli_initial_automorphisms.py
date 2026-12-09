"""Rational and symbolic checks used in the initial component stabilizer proofs."""
from itertools import combinations_with_replacement, product

import sympy as sp


def clifford_fixed_dimensions():
    for sizes, maximum in [((7, 3), 14), ((6, 4), 12)]:
        candidates = (
            sum(k * (n - k) for k, n in zip(r, sizes))
            for r in product(*(range(n + 1) for n in sizes))
            if sum(r) == 4
        )
        assert max(candidates) == maximum


def ore_trace_frame():
    columns = sp.Matrix([[1, 0, 1], [1, 1, 0], [0, 1, 2]])
    multiplications = [columns[:, i] * sp.eye(3)[i, :] for i in range(3)]
    trace_form = sp.Matrix(3, 3, lambda i, j: (multiplications[i] * multiplications[j]).trace())
    trace_vector = sp.Matrix([multiplication.trace() for multiplication in multiplications])
    e = trace_form.inv() * trace_vector
    square = columns * e.multiply_elementwise(e)
    cube = columns * e.multiply_elementwise(square)
    assert trace_form == sp.diag(1, 1, 4)
    assert sp.det(sp.Matrix.hstack(e, square, cube)) == sp.Rational(25, 32)


def klein_exchange_witness():
    p, q, v = sp.eye(3).columnspace()
    u, w = sp.Matrix([2, 1, 1]), sp.Matrix([-1, 1, 2])
    assert p.dot(v) == q.dot(v) == 0
    assert q.dot(u) == p.dot(p) and p.dot(w) == -q.dot(q)
    assert p.dot(q) + u.dot(w) == v.dot(v)
    f = (-p.dot(u), -p.dot(p), -p.dot(q), -q.dot(q), q.dot(w))
    assert sp.Matrix(3, 3, lambda i, j: f[i + j]).det() != 0
    assert p.dot(u) ** 2 * q.dot(q) * w.dot(w) != q.dot(w) ** 2 * p.dot(p) * u.dot(u)


def sklyanin_matrices():
    b, c, d = sp.symbols("b c d", nonzero=True)
    b2 = sp.I * c * d
    h = sp.Matrix([[0,b,0,0],[1,0,0,0],[0,0,0,-b/c],[0,0,c,0]])
    k = sp.Matrix([[0,0,b2,0],[0,0,0,d],[1,0,0,0],[0,-b2/d,0,0]])
    assert sp.simplify(h * k + c * d / b2 * k * h) == sp.zeros(4)
    a, beta = sp.symbols('a beta')
    gamma = -(a + beta) / (1 + a * beta)
    e, f = (1 + a) / (1 - beta), (1 - a) / (1 + gamma)
    assert sp.factor(e * (f - 1) / (f * (e - 1))) == beta*(a + 1)**2 / ((a + beta)*(a*beta + 1))


def boundary_symmetries():
    a = sp.Symbol('a')
    def term(i, j):
        return sp.eye(16)[:, 4 * i + j]
    x, y, p, q = range(4)
    r = sp.Matrix.hstack(term(x,y) - sp.I*term(y,x), term(p,q) - sp.I*term(q,p),
        term(x,x) - a*term(q,q), term(p,p) - a*term(y,y),
        term(x,q)-term(q,x)+sp.I*term(y,y), term(y,p)-term(p,y)-sp.I*term(q,q))
    perm = sp.eye(4)[:,[p,q,x,y]]
    diag = sp.diag(1,sp.I,-sp.I,-1)
    assert perm*diag*perm.inv() == -sp.I*diag.inv()
    for g in (diag, perm):
        assert sp.Matrix.hstack(r, sp.kronecker_product(g,g)*r).rank() == 6


if __name__ == "__main__":
    clifford_fixed_dimensions()
    ore_trace_frame()
    klein_exchange_witness()
    sklyanin_matrices()
    boundary_symmetries()
    print("Clifford fixed dimensions, Ore trace frame, Klein witness, two Sklyanin matrices, CY boundary group: verified.")
