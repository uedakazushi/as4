"""Uniform apolar quotient and Koszul filtration for the smooth Klein secant family."""
from itertools import product

import sympy as sp


t = sp.Symbol("t")
E = sp.eye(4)
a, b, c, d = E.columnspace()


def commutator(u, v):
    return u * v.T - v * u.T


def constant_minor(matrix, size):
    """Pivot at t=0, then certify this *same* polynomial minor is a unit."""
    at_zero = matrix.subs(t, 0)
    columns = at_zero.rref()[1]
    assert len(columns) == size
    rows = at_zero[:, columns].T.rref()[1]
    determinant = matrix.extract(rows, columns).det(method="domain-ge")
    assert determinant.is_constant() and determinant != 0
    return determinant


def presentation():
    p, q, v = sp.eye(3).columnspace()
    o = sp.zeros(3, 1)
    eta = [[-p,o,-q,o], [o,-p+q+t*v,v,p], [-q,v,-p,o], [o,p,o,q]]
    matrices = [sp.Matrix(4, 4, lambda i,j: eta[i][j][n]) for n in range(3)]
    matrices += [commutator(a,b), commutator(c,d), commutator(a,d)-commutator(b,c)]
    mu = sp.Matrix.vstack(*[sp.Matrix(list(r)).T for r in matrices])

    def volume(i,j,k,l):
        return eta[i][j].dot(eta[k][l]) + eta[i][l].dot(eta[j][k]) - eta[i][k].dot(eta[j][l])

    words = list(product(range(4), repeat=4))
    assert all(volume(*w)==volume(*w[1:],w[0]) for w in words)
    flattening = sp.Matrix(16,16,lambda i,j:volume(i//4,i%4,j//4,j%4))
    mu_columns = mu.subs(t,0).rref()[1]
    change = mu[:,mu_columns]
    assert change.det() in (-1,1)
    coordinates = change.inv()*mu
    assert flattening == coordinates.T*flattening.extract(mu_columns,mu_columns)*coordinates
    constant_minor(flattening.extract(mu_columns,mu_columns),6)
    return [
        sp.eye(1), E, mu,
        sp.Matrix(4,64,lambda i,j:volume(j//16,j//4%4,j%4,i)),
        sp.Matrix([[volume(*w) for w in words]]),
    ]


def main():
    maps = presentation()
    basis = [m.subs(t,0).rref()[1] for m in maps]
    for m, columns in zip(maps,basis):
        assert m[:,columns].det() in (-1,1)
    mu = maps[2]
    free = [i for i in range(16) if i not in basis[2]]
    quadratic = sp.zeros(16,10)
    coefficients = mu[:,basis[2]].inv()*mu[:,free]
    for j, col in enumerate(free):
        quadratic[col,j] = 1
        for i, pivot in enumerate(basis[2]):
            quadratic[pivot,j] = -coefficients[i,j]
    assert mu*quadratic == sp.zeros(6,10)

    minors = []
    for n in (3,4,5):
        previous = maps[n-1]
        words = [4*j+l for j in basis[n-2] for l in range(4)]
        multiply = previous[:,basis[n-1]].inv()*previous[:,words]
        lifted = sp.kronecker_product(multiply,E)*sp.kronecker_product(sp.eye(len(basis[n-2])),quadratic)
        target = len(basis[n]) if n<5 else 0
        minors.append(constant_minor(lifted,4*len(basis[n-1])-target))
    assert minors == [-2,2,-2]

    x, y = a+c, a-c
    ideals = {
        "0":[], "x":[x], "y":[y], "U":[x,b+d], "V":[y,b-d],
        "P":[x,d], "Q":[y,d], "H":[x,b+d,c], "N":[a,b,c,d],
    }
    chains = [
        ("x","0",x,"y"), ("y","0",y,"x"),
        ("U","x",b+d,"Q"), ("Q","y",d,"V"),
        ("V","y",b-d,"P"), ("P","x",d,"U"),
        ("H","U",c,"H"), ("N","H",b,"N"),
    ]
    dimensions = [
        (0,0,0,0), (1,3,3,1), (2,5,4,1), (3,6,4,1), (4,6,4,1)
    ]
    def left(v,n):
        words = [4**(n-1)*i+j for i in range(4) for j in basis[n-1]]
        return maps[n][:,words]*sp.kronecker_product(v,sp.eye(len(basis[n-1])))

    for generators in ideals.values():
        for n in range(1,5):
            if generators:
                m = sp.Matrix.hstack(*[left(v,n) for v in generators])
                size = dimensions[len(generators)][n-1]
                assert m.rank() == size
                assert constant_minor(m,size) in (-1,1)
    for I,J,z,K in chains:
        left_space = sp.Matrix.hstack(*[left(v,2) for v in ideals[J]]) if ideals[J] else sp.zeros(6,0)
        assert left_space.rank() == left_space.row_join(left(z,2)*sp.Matrix.hstack(*ideals[K])).rank()
        nJ, nI, nK = (len(ideals[i]) for i in (J,I,K))
        j = (0,*dimensions[nJ],0)
        i = (0,*dimensions[nI],0)
        k = (0,*dimensions[nK])
        assert all(k[n] == maps[n].rows - i[n+1] + j[n+1] for n in range(5))
        assert sp.Matrix.hstack(*ideals[J],z).rank() == nI == nJ+1
        assert sp.Matrix.hstack(*ideals[J],z,*ideals[I]).rank() == nI
    print("PASS smooth Klein regular family over Q[t], constant quotient minors -2,2,-2 and all eight colon identities")


if __name__ == "__main__":
    main()
