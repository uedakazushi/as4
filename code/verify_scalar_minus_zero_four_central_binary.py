"""Two central binary planes on the semisimple rank-four mixed scalar-negative branch."""
from itertools import combinations,product
import sympy as S

Q=S.Matrix([[0,1],[1,0]])
area=S.Matrix([[0,1],[-1,0]])
J=S.kronecker_product(area,area)
C=S.kronecker_product(Q,Q)
D=area*Q
N=J*C
basis=(S.diag(1,-1),S.Matrix([[0,1],[0,0]]),S.Matrix([[0,0],[1,0]]))


def partial(k):
    return S.Matrix(4,4,lambda i,j:k[2*(i//2)+j%2,2*(j//2)+i%2])


def native():
    t=S.symbols("t:9");lam=S.Symbol("l")
    L=sum((t[3*a+b]*S.kronecker_product(x,y) for a,x in enumerate(basis)
           for b,y in enumerate(basis)),S.zeros(4))
    H=J*L;K=H+lam*J
    assert K.is_symmetric() and partial(K)==H-lam*J
    M=K.row_join(C).col_join(C.row_join(partial(K)))
    eye=S.eye(4)
    A=eye.row_join(eye).col_join(eye.row_join(-eye))
    assert A*M*A.T==2*((H+C).row_join(lam*J).col_join((lam*J).row_join(H-C)))
    assert J*J==eye and N==S.kronecker_product(D,D) and N*N==eye
    full=J*(H+C)*J*(H-C)-lam**2*eye
    opposite=J*(H-C)*J*(H+C)-lam**2*eye
    assert ((full+opposite)/2-(L*L-(1+lam**2)*eye)).applyfunc(S.expand)==S.zeros(4)
    assert ((full-opposite)/2-(N*L-L*N)).applyfunc(S.expand)==S.zeros(4)
    # Each matrix of 2-minors appears independently via the two Lie brackets.
    rem=S.zeros(4)
    for a,b in combinations(range(3),2):
        for i,j in combinations(range(3),2):
            m=t[3*a+i]*t[3*b+j]-t[3*a+j]*t[3*b+i]
            rem+=m*S.kronecker_product(basis[a]*basis[b]-basis[b]*basis[a],
                                       basis[i]*basis[j]-basis[j]*basis[i])/2
    assert (L*L-S.trace(L*L)*eye/4-rem).applyfunc(S.expand)==S.zeros(4)
    v=S.Matrix([list(x*y-y*x) for x,y in combinations(basis,2)])
    assert v.rank()==3
    for a,b in product(range(3),repeat=2):
        part=S.kronecker_product(basis[a],basis[b])
        assert (N*part==part*N)==((a==0)==(b==0))


def perturbed():
    f,g=S.symbols("f g")
    E=S.diag(f,g)
    def value(i,j,k,l):
        return Q[i,j]*E[k,l]+E[i,j]*Q[k,l]
    assert all(value(i,j,k,l)==value(j,k,l,i) for i,j,k,l in product(range(2),repeat=4))
    q=S.Matrix(list(Q));e=S.Matrix(list(E))
    P=q.col_join(e);R=S.zeros(4,1).col_join(q)
    gram=P*R.T+R*P.T
    assert gram[:4,4:]==q*q.T and gram[4:,4:]==q*e.T+e*q.T and gram.rank()==2
    # The candidate strictly-nonbalanced 3V+1U cyclic tensor has symmetric V indices.
    a,b=S.symbols("a b");v=(a,b)
    constraints=[Q[j,k]*v[i]-Q[k,i]*v[j] for i,j,k in product(range(2),repeat=3)]
    assert S.Matrix(constraints).jacobian((a,b)).rank()==2


if __name__=="__main__":
    native()
    perturbed()
    print("PASS: balanced and central binary deformations of mixed-rank-four minus-identity, all exact Schur identities")
