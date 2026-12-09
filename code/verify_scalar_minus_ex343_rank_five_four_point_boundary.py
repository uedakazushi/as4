"""The two zero ordered-product boundaries of the four-eigenpoint scalar -I chart."""
from itertools import product

import sympy as sp
from sympy.polys.domains import QQ_I
from sympy.polys.fields import field

I = sp.I
A, B, C, D, F, G, H, K, L = variables = sp.symbols('A B C D F G H K L')
t, r, gamma = sp.symbols('t r gamma')
flip = sp.Matrix([[0, 1], [1, 0]])
eps = sp.Matrix([[0, 1], [-1, 0]])
J = sp.kronecker_product(eps, eps)
cross = sp.kronecker_product(sp.Matrix([[0, 0], [1, 0]]), flip)
zero = sp.zeros(2)


def mixed(values, g):
    a, b, c, d, f, u, h, k, l = values
    S = sp.Matrix([[a, b, d, f+2*g], [b, c, f, u], [d, f, h, k], [f+2*g, u, k, l]])
    Z = S[:2, 2:]
    shift = S-2*g*J
    M = S.row_join(cross).col_join(cross.T.row_join(shift))
    Q = J*(S+shift+cross+cross.T)/2
    R = J*(S+shift-cross-cross.T)/2
    odd = J*(S-shift+cross.T-cross)/2
    return M, Q, R, odd


def generic_graph():
    _, Q, R, odd = mixed(variables, gamma)
    diag = sp.diag(1, -1, -1, 1)
    assert Q-R == diag and odd == gamma*sp.eye(4)+sp.diag(-1, 1, -1, 1)/2
    reverse = J*odd.T*J
    q = (2*gamma+1)/(2*gamma-1)
    for n, (fixed, other) in enumerate([(-1, q), (-1, 1/q), (1, -q), (1, -1/q)]):
        for v in [fixed, other]:
            assert sp.cancel(odd[n,n]*v*v-diag[n,n]*v-reverse[n,n]) == 0


def gaussian_ideal():
    _, Q, R, odd = mixed(variables, I/2)
    eq = [sp.expand(u) for u in R*odd.inv()*Q-J*odd.T*J]
    basis = sp.groebner(eq, *variables, extension=I, order='grevlex')
    # All identities used in the two affine charts of the leading mixed part.
    needed = [B*B-A*C, K*K-H*L, A*F-B*D, A*G-B*(F+I), A*K-D*(F+I),
              A*L-F*(F+I), A*L-C*H]
    for f in needed:
        assert not basis.reduce(f)[1]


def lower(values):
    M, _, _, _ = mixed(values, I/2)
    f = sp.Matrix(sp.symbols('l:4'))
    left = sp.Matrix([f[0], f[1], 0, 0, 0, 0, f[2], f[3]])
    right = sp.Matrix([0, 0, f[2], f[3], f[0], f[1], 0, 0])
    null = sp.Matrix.hstack(*M.nullspace())
    row = (null.T*right).jacobian(f)
    assert M.rank() == 4 and row.rank() == 2
    return M, left, right, row, f


def dense(z):
    p = z*(z+I)
    return [1, 1, 1, z, z, z+I, p, p, p]


def lower_charts():
    u, v, h = sp.symbols('u v h')
    for z in [t, 0, -I]:
        M, left, right, row, f = lower(dense(z))
        low = sp.Matrix([I*v, -I*u, z*u, (z+I)*v])
        assert (row*low).applyfunc(sp.cancel) == sp.zeros(4,1)
        assert low.jacobian([u, v]).rank() == 2
    for z in [h, 0]:
        M, left, right, row, f = lower([1, 0, 0, 0, 0, 0, z, 0, 0])
        low = sp.Matrix([v, u, z*u, v])
        assert (row*low).applyfunc(sp.cancel) == sp.zeros(4,1)
        # One fixed pivot pair persists on the whole h-line (including h=0).
        M0 = M[[0,2,3,5],[0,2,3,5]]
        assert M0.det() != 0 and not M0.det().free_symbols
        index = [0,2,3,5]
        imp = (right-M[:,index]*M0.inv()*right[index,:]).jacobian(f)
        assert any(sp.simplify(imp.extract([i,j], [0,2]).det()) in [1,-1,I,-I]
                   for i in range(8) for j in range(i))


def dense_rows():
    M, left, right, _, f = lower(dense(t))
    low = [I*r, -I, t, (t+I)*r]
    left = left.subs(dict(zip(f, low)))
    right = right.subs(dict(zip(f, low)))
    idx = [0,2,3,4]
    m = -I*(t-r*r*t-I*r*r)
    assert sp.cancel((right[idx,:].T*M[idx,idx].inv()*right[idx,:])[0]-m) == 0
    full = M.row_join(left).row_join(right).row_join(sp.zeros(8,1))
    full = full.col_join(left.T.row_join(sp.Matrix([[m,0,1]])))
    full = full.col_join(right.T.row_join(sp.Matrix([[0,m,0]])))
    full = full.col_join(sp.Matrix([[0]*8+[1,0,0]]))
    mixed_words = list(product(range(2),range(2,4)))
    words = mixed_words + [w[::-1] for w in mixed_words]+[(0,1),(1,0),(2,3)]
    field0, _, _ = field('t,r', QQ_I)
    rows = []
    for k in [10,0,2,3,4,8]:
        row = {w:field0.from_expr(sp.expand(v)) for w,v in zip(words,full[k,:]) if v}
        if (2,3) in row:
            row[3,2] = row[2,3]
        rows.append(row)
    return rows


def degree_four():
    basis = {}
    def order(word):
        return (sum(i >= 2 for i in word), word)
    for relation in dense_rows():
        for offset in range(3):
            for pre in product(range(4),repeat=offset):
                for post in product(range(4),repeat=2-offset):
                    row = {pre+w+post:c for w,c in relation.items()}
                    while row:
                        head = max(row, key=order)
                        pivot = row.pop(head)
                        if head not in basis:
                            basis[head] = {w:c/pivot for w,c in row.items()}
                            break
                        for w,c in basis[head].items():
                            value = row.get(w,0)-pivot*c
                            if value:
                                row[w] = value
                            else:
                                row.pop(w, None)
    assert len(basis) == 219 and 4**4-len(basis) == 37


if __name__ == '__main__':
    generic_graph()
    gaussian_ideal()
    lower_charts()
    degree_four()
    print('PASS. Native graph pencil, Gaussian ideal, lower ranks on both closed charts, exact degree-four rank 219.')
