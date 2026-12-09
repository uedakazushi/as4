"""Second twists of the nilpotent (2,2) special branches, in characteristic zero."""
from itertools import permutations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_twists import relation_matrices


def dual_web():
    P, Q, S, T, x, y, z, w = sp.symbols("P Q S T x y z w")
    s, t = sp.I*S/2, -sp.I*T/2
    web = sp.Matrix([[x, 0, s*y, z], [0, y, -z, t*x],
                     [s*y, -z, -P*x, w], [z, t*x, w, -Q*y]])
    rows = relation_matrices(P, Q, S, T, 0, sp.I)
    twist = sp.diag(1, -sp.I, -1, sp.I)
    assert all(sp.expand((web*row*twist).trace()) == 0 for row in rows)
    assert web.extract([0, 1, 2], [0, 1, 2]).det().subs(x, 0) == -s**2*y**3
    assert web.extract([0, 1, 3], [0, 1, 3]).det().subs(y, 0) == -t**2*x**3
    assert sp.expand(web.subs({x: 0, y: 0}).det()-z**4) == 0
    chart = web.subs(x, 1)
    schur = chart[2:, 2:] - chart[2:, :2]*chart[:2, :2].inv()*chart[:2, 2:]
    assert sp.cancel(schur[0, 1] - w + z*(s*y-t/y)) == 0
    assert sp.cancel(y*schur[0, 0] + P*y + s**2*y**3 + z**2) == 0
    assert sp.cancel(y*schur[1, 1] - y*y*schur[0, 0]
                     - (s**2*y**4 + (P-Q)*y**2 - t**2)) == 0

    # At W the two diagonal Schur entries have independent linear parts x,y.
    chart = web.subs(w, 1)
    schur = chart[:2, :2] - chart[:2, 2:]*chart[2:, 2:].inv()*chart[2:, :2]
    entries = sp.Matrix([schur[0, 0], schur[1, 1]])
    assert entries.jacobian([x, y, z]).subs({x: 0, y: 0, z: 0}) == sp.eye(3)[:2, :]
    assert schur.subs({x: 0, y: 0}) == sp.Matrix([[0, z**2], [z**2, 0]])


def exchange_twists():
    P, S, v = sp.symbols("P S v", nonzero=True)
    group = sp.diag(1, sp.I, -1, -sp.I)
    exchange = sp.Matrix([[0, v, 0, 0], [1, 0, 0, 0],
                          [0, 0, 0, v], [0, 0, 1, 0]])
    sign = sp.diag(1, -1, 1, -1)
    field = sp.QQ_I.frac_field(P, S, v)
    original = relation_matrices(P, P, S, -S*v**2, 0, sp.I)

    def rank(rows):
        flat = sp.Matrix.hstack(*(row.reshape(16, 1) for row in rows))
        return DomainMatrix.from_Matrix(flat).convert_to(field).rank()

    for r in (sp.I, -sp.I):
        first = sp.diag(1, 1/r, -1, -1/r)
        rows = [row*first for row in original]
        for j in range(4):
            u = exchange*group**j
            scale = sp.I**j*v
            assert u*u == scale*sp.eye(4) and u*sign == -sign*u
            assert rank(rows + [u*row*u.T for row in rows]) == 6
            twisted = [row*u.inv().T for row in rows]
            operator = u if r == sp.I else u.inv()*sign
            square = scale if r == sp.I else -1/scale
            assert operator*operator == square*sp.eye(4)
            assert all((operator*m*operator.T-square*m.T).applyfunc(sp.cancel).is_zero_matrix
                       for m in twisted)
            assert rank([m+m.T for m in twisted]) == 4-j%2
            assert rank([m-m.T for m in twisted]) == 2+j%2


def tangent_permutations():
    j, b = sp.I, sp.symbols("b")
    points = [sp.Matrix([0, 0, 0, 1])]
    tangents = [sp.Matrix([0, 0, 1, 0])]
    for e in (1, -1):
        for h in ((1, -1) if e == 1 else (j, -j)):
            points.append(sp.Matrix([1, e, h, e*h*(1-j)]))
            tangents.append(sp.Matrix([0, 1, b/h, e*(1-j)*b/h+h*(1+j)]))

    def frame(order):
        basis = sp.Matrix.hstack(*(points[index] for index in order[:4]))
        coefficients = basis.inv()*points[order[4]]
        assert all(coefficient != 0 for coefficient in coefficients)
        return (basis*sp.diag(*coefficients)).applyfunc(sp.simplify)

    def compose(left, right):
        return tuple(left[right[index]] for index in range(5))

    order_four = (0, 3, 4, 2, 1)
    inverse_four = tuple(order_four.index(index) for index in range(5))
    inverse_frame = frame(tuple(range(5))).inv()
    images = []
    for tail in permutations((2, 3, 4)):
        cycle = (0, 1, *tail)
        mapping = {source: cycle[(index+1)%5] for index, source in enumerate(cycle)}
        order = tuple(mapping[index] for index in range(5))
        square = compose(order, order)
        if compose(order_four, compose(order, inverse_four)) not in (square, compose(square, order)):
            continue
        moved = (frame(order)*inverse_frame*tangents[0]).applyfunc(sp.simplify)
        direction = moved-moved[0]*points[1]
        images.append((direction/direction[1]).applyfunc(sp.simplify))
    assert images == [sp.Matrix([0,1,(1-j)/2,-1-2*j]),
                      sp.Matrix([0,1,(1+j)/2,2+j])]
    assert images[0] != tangents[1].subs(b, (1-j)/2)
    assert (images[1]-tangents[1].subs(b, (1+j)/2)).applyfunc(sp.simplify).is_zero_matrix


def theta_ranks(relation):
    """Use bases of both nullspaces of mu to form the full Grassmann tangent."""
    field = relation.domain
    mu_entries = {}
    for (word, j), coefficient in relation.to_dok().items():
        for a in range(4):
            mu_entries[16*a+word, 6*a+j] = coefficient
            mu_entries[4*word+a, 24+4*j+a] = coefficient
    mu = DomainMatrix.from_dok(mu_entries, (64, 48), field)
    pivots = relation.transpose().rref()[1]
    free = [word for word in range(16) if word not in pivots]
    left = mu.transpose().nullspace().to_list()
    right = mu.nullspace().to_list()
    assert len(free) == 10 and len(left) == 20 and len(right) == 4
    rows = []
    for syzygy in right:
        for functional in left:
            row = []
            for j in range(6):
                for v in free:
                    row.append(sum(
                        syzygy[6*a+j]*functional[16*a+v]
                        + syzygy[24+4*j+a]*functional[4*v+a]
                        for a in range(4)))
            rows.append(row)
    theta = DomainMatrix(rows, (80, 60), field)
    return mu.rank(), theta.rank()


def exceptional_twists():
    i = sp.I
    variables = x, y, z, w = sp.symbols("x y z w")
    X = sp.Symbol("X")
    cases = [
        (3, 1, -1, -1, (X-1)**2*(X**2+X+1),
         sp.Matrix([[-1,-1,-1,-1], [-i,i,-i,i],
                    [3,3,-1,-1], [3*i,-3*i,-i,i]])/(-2+2*i), 42),
        (5, i, -1-2*i, 1-2*i, X**4+X**3+X**2+X+1,
         sp.Matrix([[-i,1+2*i,-1,-1], [1-2*i,-i,i,-i],
                    [5,-5*i,-i,-2+i], [-5,-5*i,-2-i,-i]])/(4*i), 44),
    ]
    for n, t, P, Q, characteristic, T, tangent in cases:
        web = sp.Matrix([[x, 0, y, z], [0, y, -z, t*x],
                         [y, -z, -P*x, w], [z, t*x, w, -Q*y]])
        transformed = (T*web*T.T).applyfunc(sp.expand)
        coordinates = sp.Matrix([transformed[0, 0], transformed[1, 1],
                                 transformed[0, 3], transformed[2, 3]])
        assert (web.xreplace(dict(zip(variables, coordinates))) - transformed).applyfunc(sp.expand).is_zero_matrix
        action = coordinates.jacobian(variables)
        for matrix in (T, action):
            assert (matrix**n-sp.eye(4)).applyfunc(sp.expand).is_zero_matrix
            assert sp.expand(matrix.charpoly(X).as_expr()-characteristic) == 0
        point = sp.Matrix([0, 0, 0, 1])
        image = action*point
        assert any(value != 0 for value in image[:3])  # n is prime, hence the orbit has size n.
        if n == 3:
            simple = [sp.Matrix([1,r,k,2*r*k]) for r in (i, -i) for k in (1+r, -1-r)]
            tetrahedron = sp.Matrix.hstack(*simple)
            assert all(value != 0 for value in tetrahedron.inv()*sp.Matrix([0,0,1,0]))
        source = relation_matrices(P, Q, -2*i, 2*i*t, 0, i)
        symmetric = [m*sp.diag(1, -i, -1, i) for m in source]
        relation = sp.Matrix.hstack(*[(m*T).reshape(16, 1) for m in symmetric]).applyfunc(sp.expand)
        actual = theta_ranks(DomainMatrix.from_Matrix(relation).convert_to(sp.QQ_I))
        assert actual == (44, tangent)
        print(f"Order {n}: rank(mu), rank(Theta) = {actual}")


if __name__ == "__main__":
    dual_web()
    exchange_twists()
    tangent_permutations()
    exceptional_twists()
    print("PASS: dual quadrics, both exchange parities, two projective-frame tangents, and both component certificates.")
