"""The two possible order-three equivariant Frobenius products on a contained Klein line."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_six_even_markings import pair


def contained(v,u,etale):
    q0,q1,q2,q3 = (pair(i,i) for i in range(4))
    bc = pair(2,3)
    if etale:
        first = q0+9*v*q1+bc
        second = pair(0,1)+(1+9*(u-v))*q1-bc
        third = pair(0,2)+q3
    else:
        first = q0+v*q1
        second = pair(0,1)+u*q1+bc
        third = pair(0,2)
    return sp.Matrix.hstack(first,second,third,pair(0,3)+q2,pair(1,2,-1),pair(1,3,-1))


def tangent(i):
    t = sp.Symbol('T')
    gram = sp.Matrix([[2*t**i,1+t**3],[1+t**3,3*t**(3-i)]])
    q = sp.kronecker_product(sp.Matrix([[1,t],[t,t**2]]),gram)
    q = q.applyfunc(lambda f: sp.rem(f,t**4-t,t))
    columns = [q.applyfunc(lambda f: f.coeff(t,j)).reshape(16,1) for j in range(4)]
    return sp.Matrix.hstack(*columns,pair(2,3,-1),pair(2,1,-1)+pair(0,3,-1))


def main():
    for etale in (True,False):
        relation = contained(2,3,etale)
        for root in (35,61):
            weights = (0,0,1,2)
            twist = sp.Matrix(16,6,lambda i,j:relation[i,j]*pow(root,weights[i%4],97))
            assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.GF(97)))==(44,43)
    for c,i in ((1,2),(2,1)):
        weights = (1,2,(1+c)%3,(2+c)%3)
        rel = tangent(i)
        twist = sp.Matrix(16,6,lambda k,j:rel[k,j]*pow(35,weights[k%4],97))
        assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.GF(97)))==(44,44)
    A,B,d,f,e = sp.symbols('A B d f e',nonzero=True)
    v,u = (A+B*d*f)/(9*e**2),(A/e**2-1)/9
    assert sp.cancel(e**2*(1+9*u)-A)==0
    assert sp.cancel(-e**2*(1+9*(u-v))/(d*f)-B)==0
    x0,x1,x2,x3=(pair(i,i) for i in range(4))
    symmetric=sp.Matrix.hstack(*(pair(i,j) for i in range(4) for j in range(i,4)))
    quadrics=sp.Matrix.hstack(pair(0,1),x0+2*x1+3*pair(2,3)/2,
                             x2+5*pair(1,3)/2,x3+7*pair(1,2)/2)
    cols=[symmetric*v for v in (quadrics.T*symmetric).nullspace()]
    rel=sp.Matrix.hstack(*(v*sp.ilcm(*(k.q for k in v)) for v in cols))
    for root in (35,61):
        twist=sp.Matrix(16,6,lambda i,j:rel[i,j]*(-1,1,root,root**2)[i%4])
        assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.GF(97)))==(44,43)
    print('PASS etale/local/Clifford products (44,43), tangent pencils (44,44), smoothing identities.')


if __name__=='__main__':
    main()
