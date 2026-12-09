"""Check ternary cubic corrections, native quotients, and three normal quadrics."""

from itertools import product

import sympy as sp


def native(eps, delta, h, c, *, all_coefficients=False):
    q = sp.Matrix([[0, 1], [-delta, 0]])
    h_graph = sp.diag(delta*h, h)
    k_t = h_graph.inv()*q.T
    eta = eps*delta
    b = 3 if delta == 1 else 0
    a = 2
    d = {(1, 1): sp.Matrix([[2, 3], [3, -1]]), (-1, 1): sp.zeros(2),
         (1, -1): sp.Matrix([[0, 2], [-2, 0]]), (-1, -1): sp.diag(3, 2)}[eps, delta]
    if all_coefficients:
        a, b0, c, dxx, dxy, dyy = sp.symbols("a b c dxx dxy dyy")
        b = b0 if delta == 1 else 0
        d = {(1, 1): sp.Matrix([[dxx, dxy], [dxy, dyy]]),
             (-1, 1): sp.zeros(2),
             (1, -1): sp.Matrix([[0, dxy], [-dxy, 0]]),
             (-1, -1): sp.diag(dxx, dyy)}[eps, delta]
    top = {}
    signs = (eps, eps, eps, -eps)

    def orbit(word, value):
        for _ in range(4):
            assert sp.expand(top.setdefault(word, value)-value) == 0
            value *= -signs[word[-1]]
            word = (word[-1],) + word[:-1]

    for i, j in product(range(2), repeat=2):
        orbit((i, j, 3, 3), q[i, j])
        orbit((i, 3, j, 3), k_t[i, j])
    orbit((0, 2, 2, 2), 1)
    cube = [a, 0, b, c, 0, -delta*c, c, 0]
    for ijk, value in enumerate(cube):
        orbit((ijk//4, ijk//2 % 2, ijk % 2, 2), value)
    for i, j, k, m in product(range(2), repeat=4):
        orbit((i, j, k, m), q[i, j]*d[k, m] + d[i, j]*q[k, m])
    letters = range(4)
    words = list(product(letters, repeat=2))
    flatten = sp.Matrix([[top.get(left+right, 0) for right in words] for left in words])
    rel = sp.zeros(16, 6)
    rel[1, 0], rel[4, 0] = 1, -delta
    rel[2, 1], rel[8, 1] = 1, -eps
    rel[10, 2], rel[0, 2], rel[1, 2], rel[5, 2] = 1, a, b, c
    rel[12, 3], rel[3, 3] = 1, -delta*h
    rel[13, 4], rel[7, 4] = 1, -h
    for i, j in product(range(2), repeat=2):
        rel[4*i+j, 5] = d[i, j]
    rel[15, 5], rel[6, 5], rel[8, 5], rel[9, 5] = 1, c, eps*b, eta*c
    if all_coefficients:
        # The pivot rows are xy, xz, zz, tx, ty, tt in the native word basis.
        rows = [1, 2, 10, 12, 13, 15]
        frame = rel[rows, :]
        assert frame.det() == 1
        minor = sp.expand(flatten[rows, rows].det())
        assert not minor.free_symbols and minor != 0
        assert (rel*frame.inv()*flatten[rows, :] - flatten).applyfunc(sp.expand).is_zero_matrix
    else:
        assert flatten.rank() == rel.row_join(flatten).rank() == 6
    sub = (1, 2, 3)
    qwords = list(product(sub, repeat=2))
    qrel = rel[[4*i+j for i, j in qwords], :]
    right = sp.Matrix([[top.get((0,) + w + (j,), 0) for j in sub] for w in qwords])
    left = sp.Matrix([[top.get((0, j) + w, 0) for j in sub] for w in qwords])
    if all_coefficients:
        # Read off the projected coefficients of zz, ty, tt. The three
        # corresponding coefficients of the quotient relations form I_3.
        rows = [qwords.index(word) for word in ((2, 2), (3, 1), (3, 3))]
        basis = qrel[:, [2, 4, 5]]
        assert basis[rows, :] == sp.eye(3)
        for contractions in (right, left):
            coordinates = contractions[rows, :]
            det = sp.expand(coordinates.det())
            assert not det.free_symbols and det != 0
            assert (basis*coordinates - contractions).applyfunc(sp.expand).is_zero_matrix
    else:
        assert qrel.rank() == right.rank() == left.rank() == sp.Matrix.hstack(qrel, right, left).rank() == 3


def cubic_solutions(delta):
    q = sp.Matrix([0, 1, -delta, 0])
    perp = sp.Matrix.hstack(*q.T.nullspace()).T
    c = sp.symbols("c:8")
    t = sp.Matrix(4, 2, lambda ij, k: c[2*ij+k])
    v = sp.Matrix(4, 2, lambda ij, k: c[4*k+ij])
    equations = list(perp*t[:, 1]) + list(perp*v[:, 1]) + list(perp*(t[:, 0]-v[:, 0]))
    matrix = sp.linear_eq_to_matrix(equations, c)[0]
    basis = sp.eye(8)
    candidates = [basis.col(0), basis.col(3)-delta*basis.col(5)+basis.col(6)]
    if delta == 1:
        candidates.append(basis.col(2))
    columns = sp.Matrix.hstack(*candidates)
    assert matrix*columns == sp.zeros(matrix.rows, len(candidates))
    assert 8-matrix.rank() == columns.rank()


def normal_cubic_identities(eps, delta, h):
    # Left and right cubic relation insertions of the quotient, keeping the
    # coefficient of each normal commutation identity exact.
    eta = eps*delta
    c = sp.Symbol("c", nonzero=True)
    d = sp.Symbol("d") if eta == 1 else 0
    y, z, t = [sp.eye(3).col(i) for i in range(3)]
    mul = sp.kronecker_product
    yy, tt = mul(y, y), mul(t, t)
    g = mul(y, z) + eta*mul(z, y)
    r = mul(t, z) - mul(z, t)/h
    rel = sp.Matrix.hstack(mul(z, z)+c*yy, mul(t, y)-h*mul(y, t), tt+d*yy+c*g)
    ideal = mul(rel, sp.eye(3)).row_join(mul(sp.eye(3), rel))
    tests = sp.Matrix.hstack(mul(t, r)+mul(r, t)/h, mul(r, z)+mul(z, r)/h,
                             mul(y, r)+h*mul(r, y), mul(t, g)-mul(g, t),
                             mul(yy, z)-mul(z, yy), mul(tt, z)-eta*mul(z, tt))
    for annihilator in ideal.T.nullspace():
        assert (annihilator.T*tests).applyfunc(sp.cancel) == sp.zeros(1, tests.cols)


def main():
    for delta in (-1, 1):
        cubic_solutions(delta)
        for eps in (-1, 1):
            for h in (sp.sqrt(eps*delta), -sp.sqrt(eps*delta)):
                native(eps, delta, h, 0)
                native(eps, delta, h, 5)
                native(eps, delta, h, None, all_coefficients=True)
                normal_cubic_identities(eps, delta, h)
    print("PASS cubic hyperplane eigenlines: all signed cubic solutions, native six relations, quotient syzygies and normal quadratic identities")


if __name__ == "__main__":
    main()
