"""Exact exceptional hyperplane cubic kernels and affine cyclic quartic fibers."""

import itertools

import sympy as sp


A, B, M, D, L = sp.symbols("a b m d l")
I2 = sp.eye(2)
SYM = sp.Matrix([[0, 1], [1, 0]])
ALT = sp.Matrix([[0, 1], [-1, 0]])


def models():
    return [
        (I2, 1, [A,M,M,0,M,0,0,M], sp.Matrix([[M**2/2+D,L],[L,M**2/2-D]])),
        (I2,-1, [0,M,-M,0,M,0,0,M], sp.Matrix([[-M**2/2+D,L],[L,-M**2/2-D]])),
        (SYM,1,[A,0,0,M,0,M,M,0], sp.Matrix([[D,A*M/2],[A*M/2,L]])),
        (SYM,-1,[0,0,B,0,0,0,0,0], sp.Matrix([[D,-B**2/4],[B**2/4,L]])),
        (ALT,1,[A,0,B,M,0,-M,M,0], sp.Matrix([[-A*B/2,-A*M/2-B**2/4],
                                                 [A*M/2-B**2/4,-B*M/2]])),
        *[(sp.Matrix([[0,1],[-p,0]]),-1,[0,0,0,-M,0,p*M,M,0],
           D*sp.Matrix([[0,-p],[1,0]])) for p in (sp.I,-sp.I)]
    ]


def cycle(matrix):
    return [matrix[2*i+j,2*k+ell]-matrix[2*ell+i,2*j+k]
            for i,j,k,ell in itertools.product(range(2), repeat=4)]


def check_fiber(form, tau, proposed, expected_d):
    coeffs = sp.symbols("c:8")
    q = form.reshape(4,1)
    perp = sp.Matrix.hstack(*q.T.nullspace()).T
    t = sp.Matrix(4,2, lambda ij,k: coeffs[2*ij+k])
    v = sp.Matrix(4,2, lambda ij,k: coeffs[4*k+ij])
    eq = sp.Matrix.vstack(perp*t[:,1],perp*v[:,1],perp*(t[:,0]-tau*v[:,0]))
    first = sp.linear_eq_to_matrix(list(eq), coeffs)[0]
    result = sp.Matrix(proposed)
    dimension = result.jacobian([A,B,M]).rank()
    assert first.rank() == 8-dimension and (first*result).applyfunc(sp.expand) == sp.zeros(first.rows,1)
    e = t[:,0].subs(dict(zip(coeffs, proposed)))
    data = sp.Matrix(sp.symbols("d:4"))
    # x**4 is cyclic already, so it drops from these linear tests.
    quartic = e*e.T + q*data.T + data*q.T
    second, rhs = sp.linear_eq_to_matrix(cycle(quartic), list(data))
    point = expected_d.reshape(4,1)
    assert (second*point-rhs).applyfunc(sp.expand) == sp.zeros(16,1)
    assert 4-second.rank() == point.jacobian([D,L]).rank()


def main():
    for row in models():
        check_fiber(*row)
    print("PASS quartic hyperplanes: all cubic kernels and all cyclic affine quartic fibers, including both fourth-root embeddings")


if __name__ == "__main__":
    main()
