"""Scalar -I two-commutator mixed split tensors and their square-scalar identity."""
from itertools import combinations, product

import sympy as sp


def main():
    d = sp.diag(1,-1)
    e = sp.Matrix([[0,1],[0,0]])
    f = e.T
    basis = [d,e,f]
    eps = e-f
    J = sp.kronecker_product(eps,eps)
    L = sp.Matrix(3,3,sp.symbols("u:9"))
    N = sum((L[i,j]*sp.kronecker_product(basis[i],basis[j]) for i,j in product(range(3),repeat=2)),
            sp.zeros(4))
    K = J*N
    lam = sp.Symbol("lambda")
    S = K+lam*J
    partial = sp.Matrix(4,4,lambda i,j:S[2*(i//2)+j%2,2*(j//2)+i%2])
    assert K.is_symmetric() and partial==K-lam*J and J**2==sp.eye(4)
    pairs = list(combinations(range(3),2))
    second = sp.zeros(4)
    for h,i in pairs:
        for j,k in pairs:
            ldet = L.extract((h,i),(j,k)).det()
            second += ldet*sp.kronecker_product(basis[h]*basis[i]-basis[i]*basis[h],
                                                basis[j]*basis[k]-basis[k]*basis[j])/2
    ns = N*N
    assert (ns-sp.eye(4)*sp.trace(ns)/4-second).applyfunc(sp.expand).is_zero_matrix

    # Add the mixed block in symmetric/alternating coordinates and then convert
    # to ordered U,W and W,U words. The resulting companion is (c+T)/lambda.
    z,C,h = sp.symbols("z c L", nonzero=True)
    law = z*z-h*h-C*C
    crossing = -(z+h+C)/(z+h-C)
    numerator = sp.fraction(sp.factor(crossing+(z+C)/h))[0]
    assert sp.rem(numerator,law,z)==0
    q = sp.Symbol("q")
    assert sp.rem((q+z)*(-q+z)-1,z*z-1-q*q,z)==0
    print("PASS partial-transpose curvature, all nine second minors, and the mixed crossing companion")


if __name__ == "__main__":
    main()
