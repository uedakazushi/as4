"""Single opposite pair on the two marked planes: the surviving reflection family."""
from itertools import product

import sympy as sp

from verify_moduli_cy_external_components import check_tangent


def main():
    a = sp.Symbol('a',nonzero=True)
    relations = sp.zeros(16,6)
    terms = [((1,0,1),(0,1,1)),((2,2,1),(3,3,-1)),
             ((2,0,1),(0,2,-a)),((2,1,1),(1,2,a)),
             ((3,0,1),(1,3,-a)),((3,1,1),(0,3,-a))]
    for j,row in enumerate(terms):
        for u,v,k in row:
            relations[4*u+v,j] = k
    check_tangent("D,J",relations,{a:2},(44,45,14,1,15),field=sp.QQ)
    K = sp.zeros(6)
    for u,v,x in [(0,1,1),(1,0,1),(2,3,-1),(3,2,1),(4,4,1),(5,5,1)]:
        K[u,v] = x
    assert K.det() == -1
    rows = relations.subs(a,1)
    top = rows*K*rows.T
    eigenvalues = (-1,-1,1,-1)
    assert all(top[4*l+i,4*j+k] == -eigenvalues[l]*top[4*i+j,4*k+l]
               for i,j,k,l in product(range(4),repeat=4))
    flat = sp.Matrix(4,64,lambda i,j:top[4*i+j//16,j%16])
    assert abs(flat[:,(6,7,10,26)].det()) == 1
    Q=sp.Matrix([[0,1],[1,0]])
    D,S = sp.I*sp.diag(1,-1),sp.I*Q
    assert D**2 == S**2 == -Q.T*Q.inv()
    assert D*Q*D.T == Q and S*Q*S.T == -Q
    print('PASS two signed similitudes, full top and tangent.')


if __name__ == '__main__':
    main()
