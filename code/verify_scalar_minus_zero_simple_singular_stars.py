"""Complementary three-minors, singular-star normal forms and exact fibre reconstruction."""
from itertools import combinations

import sympy as sp

from verify_scalar_minus_zero_simple_one_binary import EDGES, SPECTRUM, native_blocks


def star_forms():
    s, t = sp.symbols("s t")
    one = sp.ones(3)
    two = sp.Matrix([[1, 1, 1], [1, 1, 1], [1, 1, s]])
    dense = sp.Matrix([[-1-s, 1, s], [1, -1-t, t], [s, t, -s-t]])
    missing = sp.Matrix([[1, 0, -1], [0, s, -s], [-1, -s, 1+s]])
    for mat, null, minor in (
        (two, (1, -1, 0), s-1),
        (dense, (1, 1, 1), s+t+s*t),
        (missing, (1, 1, 1), s),
    ):
        assert mat*sp.Matrix(null) == sp.zeros(3, 1)
        pair = (0, 2) if mat == two else (0, 1)
        assert sp.expand(mat.extract(pair, pair).det()-minor) == 0
    assert one.rank() == 1


def blocks(roots, vertex):
    _, gram, mixed, curvature = native_blocks(roots)
    star = [i for i, edge in enumerate(EDGES) if vertex in edge]
    triangle = [5-i for i in star]
    order = star+triangle
    norm = mixed.inv().T*curvature*mixed.inv()
    sign = sp.diag(*[1 if EDGES[i][0] == vertex else -1 for i in star])
    a = gram.extract(star, star)
    assert curvature.extract(star, star) == sign*a*sign
    scale = sp.diag(*[sign[k, k]/mixed[triangle[k], star[k]] for k in range(3)])
    f = norm.extract(triangle, triangle)
    assert (f-scale*a*scale).applyfunc(sp.cancel) == sp.zeros(3)
    principal_weight = sp.prod((roots[i]-roots[j])**2 for i, j in (EDGES[k] for k in triangle))
    assert sp.cancel(scale.det()**2*principal_weight) == 1
    h = gram.extract(star, triangle)
    b = gram.extract(triangle, triangle)
    e = norm.extract(star, star)
    k = norm.extract(star, triangle)
    # With the upper two blocks fixed, E is linear in just the entries of B.
    assert e.free_symbols - set(roots) <= b.free_symbols
    assert not (a.free_symbols | h.free_symbols) & b.free_symbols
    assert not (k.free_symbols - set(roots)) - h.free_symbols
    full = (gram*norm-sp.eye(6)).extract(order, order)
    parts = (a*e+h*k.T-sp.eye(3), a*k+h*f, h.T*e+b*k.T, h.T*k+b*f-sp.eye(3))
    assembled = parts[0].row_join(parts[1]).col_join(parts[2].row_join(parts[3]))
    assert (full-assembled).applyfunc(sp.expand) == sp.zeros(6)
    return a, h, b, e, k, f


def complete_triangle(a, h, b, e, k, f, values, missing=()):
    """Return the affine solution set's linear equations, or None for an empty open fibre.

    The caller fixes the star and cross block, with their prescribed support.
    Unspecified entries of the triangle and all its diagonal entries are required nonzero.
    """
    zeros = {v: 0 for v in missing}
    b, e = b.xreplace(zeros), e.xreplace(zeros)
    a, h, k, f = [m.subs(values) for m in (a, h, k, f)]
    e = e.subs(values)
    if a*k+h*f != sp.zeros(3):
        return None
    variables = sorted(b.free_symbols, key=str)
    equations = list(a*e+h*k.T-sp.eye(3))+list(h.T*k+b*f-sp.eye(3))+list(h.T*e+b*k.T)
    matrix, rhs = sp.linear_eq_to_matrix(equations, variables)
    augmented = matrix.row_join(rhs)
    rank = matrix.rank()
    if augmented.rank() != rank:
        return None
    for i in range(len(variables)):
        coordinate = sp.zeros(1, len(variables)+1)
        coordinate[i] = 1
        if augmented.col_join(coordinate).rank() == rank:
            return None
    return variables, matrix, rhs


def check():
    star_forms()
    roots = SPECTRUM
    z, w = roots[2:]
    for v in range(4):
        blocks(roots, v)
    x = sp.Symbol("x")
    f = sp.prod(x-r for r in roots)
    for i, j in combinations(range(4), 2):
        a, b = roots[i], roots[j]
        c, d = [roots[k] for k in range(4) if k not in (i, j)]
        u, v = f.diff(x).subs(x, a), f.diff(x).subs(x, b)
        assert sp.cancel(u+v-(a-b)**2*(a+b-c-d)) == 0
        assert sp.cancel(u-v-(a-b)*((a-c)*(a-d)+(b-c)*(b-d))) == 0
    assert sp.expand(z*(z-1)+w*(w-1)-(z**2-z+w**2-w)) == 0
    # Synthetic block data exercise consistent, inconsistent, and forced-zero fibres.
    # A singular star also has a valid completion: G is an invertible block swap.
    b = sp.Matrix(3, 3, sp.symbols("b:9"))
    zero = sp.zeros(3)
    eye = sp.eye(3)
    for k, e, expected in [(eye, -b+sp.ones(3), False), (eye, -b, True),
                           (2*eye, -b, False), (eye, zero, False)]:
        answer = complete_triangle(zero, eye, b, e, k, zero, {})
        assert (answer is not None) == expected
    # Zero triangle off-diagonals are allowed only when specified by the support.
    sym = sp.diag(*sp.symbols("v:3"))
    assert complete_triangle(zero, eye, sym, zero, eye, zero, {}) is None
    print("PASS: four star identities, all singular normal forms and affine open-fibre tests.")


if __name__ == "__main__":
    check()
