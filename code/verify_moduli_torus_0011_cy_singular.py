"""Generic Hilbert obstructions for every singular-pure balanced CY chart."""
from itertools import combinations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_central_binary_component import mu_matrix
from verify_moduli_torus_0011_primitive import K, relation_plane


Q = sp.Matrix([[0, 1], [0, 0]])
x, y = sp.eye(2)[:, 0], sp.eye(2)[:, 1]
xx = x*x.T
a, d, i, j, k, n, u, v, h, ell = sp.symbols('a d i j k n u v h ell')


def quartic_dimension(relation, field):
    """Dimension of the (3,1) piece by all placements of the six relations."""
    words = [w for w in product(range(4), repeat=4) if sum(c >= 2 for c in w) == 1]
    index = {w: t for t, w in enumerate(words)}
    entries = {}
    count = 0
    for pos in range(3):
        for other in product(range(4), repeat=2):
            for col in range(6):
                occupied = False
                for f, g in product(range(4), repeat=2):
                    word = other[:pos]+(f, g)+other[pos:]
                    val = relation[4*f+g, col]
                    if word in index and val:
                        entries[index[word], count] = field.convert(sp.cancel(val))
                        occupied = True
                count += occupied
    return len(words)-DomainMatrix.from_dok(entries, (len(words), count), field).rank()


def mixed(pure, gram):
    phase = gram[0, 3]-gram[1, 2]
    cross = -sp.kronecker_product(Q.T, pure)
    return gram.row_join(cross).col_join(cross.T.row_join(phase*K-gram))


def check(pure, gram, target, quartic=False):
    relations = relation_plane(Q, pure, mixed(pure, gram))
    field = sp.QQ.frac_field(*sorted(relations.free_symbols, key=str))
    assert DomainMatrix.from_Matrix(mu_matrix(relations)).convert_to(field).rank() == target
    if quartic:
        assert quartic_dimension(relations, field) == 10


def two_singular():
    b = sp.eye(4)[:, 2]

    def pairing(z):
        return b*z.T+z*b.T

    check(Q, pairing(sp.Matrix([u, 0, h, v])), 42)
    z = sp.Matrix([1, u, v, u*v])
    check(Q, h*z*z.T, 42)
    check(Q, -ell*pairing(sp.Matrix([u, 1, u*v, v])), 42)
    for z in (sp.Matrix([u, 1, 0, 0]), sp.Matrix([0, 1, 0, u])):
        for sign in (1, -1):
            check(Q, -sign*pairing(z)+h*z*z.T, 43)


def one_singular():
    pure = sp.Matrix([[i, j], [k, n]])

    def block(e, f, g):
        return e.row_join(f).col_join(f.T.row_join(g))

    def chart(f, params, target, quartic=False):
        gram = block(a*xx, f, d*xx)
        check(pure.subs(params, simultaneous=True), gram.subs(params, simultaneous=True),
              target, quartic)

    check(pure, sp.zeros(4), 40)
    chart(xx, {a: 0, d: 0, n: 0}, 42)
    chart(x*y.T, {a: 0, d: 0, i: 0}, 42)
    for sign in (1, -1):
        chart(x*y.T, {d: 0, i: 0, k: sign}, 43)
        chart(x*y.T, {a: 0, i: 0, j: sign}, 43)
        ds = (k*k-1)/(a*n*n)
        chart(x*y.T, {d: ds, i: -sign*a*ds*n, j: -sign*k}, 44, True)

    # Every displayed rank necessity is a signed 5-minor of the six active rows.
    delta = i*n-j*k
    for f, necessities in (
        (xx, [n*delta, a*j*delta, d*k*delta]),
        (x*y.T, [a*d*(j*j-1)-i*i, a*d*(k*k-1)-i*i, a*d*n+i*delta,
                 a*d*n*delta+i, a*(k*delta+j), d*(j*delta+k),
                 a*(a*d*n*n-k*k+1), d*(a*d*n*n-j*j+1)])):
        co = mixed(pure, block(a*xx, f, d*xx))
        active = [r for r in range(8) if any(co.row(r))]
        minors = set()
        for rows in combinations(active, 5):
            for cols in combinations(active, 5):
                det = co[rows, cols].det(method='domain-ge').expand()
                minors.update((det, -det))
        assert all(eq.expand() in minors for eq in necessities)


if __name__ == '__main__':
    two_singular()
    one_singular()
    print('PASS: every singular pure chart violates the cubic or (3,1) Hilbert dimension.')
