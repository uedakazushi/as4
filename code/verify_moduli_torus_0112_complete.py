"""Marked 0112 endpoint products: cubic pencils, collision, Frobenius and ranks."""
from itertools import product

import sympy as sp

from verify_moduli_cy_external_components import check_tangent

a, r, q = sp.symbols("a r q", nonzero=True)
swap = sp.Matrix([[0,1],[1,0]])
eye = sp.eye(2)


def graph(T, S, F, G=None, rate=None):
    """Columns are the two product relations, followed by four mixed graphs."""
    result = sp.zeros(16,6)
    if G is None:
        result[4,0], result[1,0] = 1,1
        result[14,1], result[11,1] = 1,-rate
        result[1,1] = -1
    else:
        for j,(left,form) in enumerate([(11,F),(14,G)]):
            result[left,j] = 1
            for u,v in product(range(2),repeat=2):
                result[4*u+v,j] = -form[u,v]
    for j,matrix in enumerate((T,S)):
        axis = j+2
        for i in range(2):
            col = 2+2*j+i
            result[4*axis+i,col] = 1
            for k in range(2):
                result[4*k+axis,col] = -matrix[k,i]
    return result


def pencils():
    f,h,g,k,p = sp.symbols("f h g k p", nonzero=True)
    delta = f*k-g*h
    diag = sp.diag
    def tangent(x,y):
        return sp.Matrix([[x,y],[p*y,0]])
    cases = [
        (diag(f,h),diag(g,k),diag(h/k,f/g),eye,eye,(0,1,3,4,6,7),g*k),
        (sp.Matrix([[0,f],[h,0]]),sp.Matrix([[0,g],[k,0]]),
         diag(h/k,f/g),diag(-g/k,-k/g),diag(-f/h,-h/f),(1,2,3,4,5,6),g*k),
        (tangent(f,h),tangent(g,k),sp.Matrix([[h/k,-p*delta/k**2],[0,h/k]]),
         sp.Matrix([[1,(p-1)*g/k],[0,p**2]]),sp.Matrix([[1,(p-1)*f/h],[0,p**2]]),
         (0,1,2,3,4,5),-k**2)]
    kp = sp.kronecker_product
    for F,G,M,C,D,rows,minor in cases:
        F,G = F.reshape(4,1),G.reshape(4,1)
        system = sp.Matrix.hstack(*[kp(G,eye[:,i]) for i in range(2)],
                                  *[kp(eye[:,i],F) for i in range(2)],
                                  *[-kp(eye[:,i],G) for i in range(2)])
        assert sp.factor(system[list(rows),:].det()-minor*delta**2) == 0
        rhs = sp.Matrix.hstack(*[kp(F,eye[:,i]) for i in range(2)])
        assert (system*sp.Matrix.vstack(M,C,D*M)-rhs).applyfunc(sp.factor).is_zero_matrix


def collision():
    s = sp.Symbol("s")
    H = sp.Matrix([[1,1],[s,-s]])
    ratio = 2*s-1
    products = [sp.Matrix([[0,1],[ratio,0]]),sp.Matrix([[0,ratio],[1,0]])]
    K = sp.Matrix([[0,1],[-1,0]])
    Z = sp.diag(1,0)
    for F,limit in zip(products,[Z-K,Z+K]):
        assert (H*F*H.T/(2*s)).applyfunc(sp.cancel).subs(s,0) == limit
    T = H*swap*H.inv()
    C = H*sp.diag(-ratio,-1/ratio)*H.inv()
    assert T.applyfunc(sp.cancel) == sp.diag(1,-1)
    assert C.applyfunc(sp.cancel).subs(s,0) == sp.Matrix([[1,-2],[0,1]])


def check_top(R,K,eigenvalues,pivots,minor):
    tensor = (R*K*R.T).applyfunc(sp.factor)
    for i,j,k,l in product(range(4),repeat=4):
        assert sp.factor(tensor[4*l+i,4*j+k]+eigenvalues[l]*tensor[4*i+j,4*k+l]) == 0
    # Rotation already proves membership in the middle relation space.
    flat = sp.Matrix(4,64,lambda i,j:tensor[4*i+j//16,j%16])
    assert sp.factor(flat[:,pivots].det()-minor) == 0


def check_families():
    X = sp.Matrix([[0,1],[r,0]])
    T = a*swap
    C = sp.diag(-r,-1/r)
    R = graph(T,T.inv()*C,X,T.inv()*X*T.inv().T)
    K = sp.zeros(6)
    K[0,0],K[1,1] = -1/r,1/r
    K[2,4] = K[4,2] = 1/r
    K[3,5] = K[5,3] = 1
    assert sp.factor(K.det()+r**-4) == 0
    check_top(R.subs(a,1),K,(1,1,1,1),(4,6,7,17),(r-1)**2*(r+1)**2/r**3)
    check_tangent("independent products",R,{a:2,r:3},(44,44,14,2,16),field=sp.QQ)
    P = graph(T,-T.inv(),None,rate=q)
    check_tangent("one central product",P,{a:2,q:3},(44,44,14,2,16),field=sp.QQ)

    R = graph(eye,sp.diag(1,-1),eye,eye)
    K = sp.zeros(6)
    K[0,0],K[1,1],K[2,4],K[3,5],K[4,2],K[5,3] = -1,1,-1,1,1,1
    assert K.det() == 1
    check_top(R,K,(-1,1,1,1),(2,3,11,27),1)


if __name__ == "__main__":
    pencils()
    collision()
    check_families()
    print("PASS: cubic pencil equations, unit minors, collision, two tops and component ranks.")
