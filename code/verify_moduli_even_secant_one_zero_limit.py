"""A smooth ambient point and the ruling for the decomposable mixed kernel."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_scalar_minus_two_even_secant_one_zero import gram


def check():
    s,t,theta = 1,2,3
    A,C = (1,2,3,7),(3,5,7,11)
    J = sp.Matrix([[A[3],A[2]],[A[2],A[1]]])
    K = sp.Matrix([[C[3],C[2]],[C[2],C[1]]])
    q,r = sp.Matrix([A[1],A[0]]),sp.Matrix([C[1],C[0]])
    v = sp.Matrix([1,0])
    m,n = J.inv()*q,K.inv()*r
    phi = -theta*m[0]/n[0]
    assert phi == -sp.Rational(9,10)
    xa = sp.Matrix.hstack(s*s*q+theta*v,s*q,q)
    xc = sp.Matrix.hstack(r,t*r,t*t*r+phi*v)
    F = xa.T*J.inv()*xa+xc.T*K.inv()*xc
    assert F[0,2] == F[1,1]
    ff = (F[0,0],F[0,1],F[0,2],F[1,2],F[2,2])
    M = gram(s,t,A,C,theta,phi,ff)
    assert M.rank()==4 and M[:,[1,3,5]].rank()==3 and M[:,[0,1,3,4,5]].rank()==4
    G = sp.diag(M,-theta,-phi)
    ann = G[:,[0,1,7]]
    proj = sp.Matrix.hstack(*ann.T.nullspace()).T*G
    e = sp.eye(9)
    prod = [[e[:,4],e[:,3],e[:,5]],
            [e[:,3],e[:,2],t*e[:,3]+e[:,8]],
            [e[:,5],t*e[:,3]-e[:,8],e[:,6]]]
    bmult = proj*sp.Matrix.hstack(*prod[0])
    p, = bmult.nullspace()
    emult = proj*sum((p[i]*sp.Matrix.hstack(*row) for i,row in enumerate(prod)),sp.zeros(9,3))
    assert bmult.rank() == emult.rank() == 2

    unit = sp.eye(16)
    def pair(i,j,sgn=1):
        return unit[:,4*i+j]+sgn*unit[:,4*j+i]
    cols = [pair(0,1,-1),pair(2,3,-1)]
    for i,j,k,scale,P,coef,V in ((0,3,1,s,m,theta,J.inv()*v),(2,1,3,t,n,phi,K.inv()*v)):
        form = unit[:,5*j]+scale*pair(j,k)+scale**2*unit[:,5*k]
        cols.extend((unit[:,5*i]+P[0]*form+coef*V[0]*unit[:,5*k],
                     pair(i,j)+scale*pair(i,k)+P[1]*form+coef*V[1]*unit[:,5*k]))
    rel = sp.Matrix.hstack(*cols)
    assert theta_ranks(DomainMatrix.from_Matrix(rel).convert_to(sp.QQ)) == (44,37)

    ep,rho,L,B = sp.symbols('epsilon rho L B')
    for line in [(L,B,ep**2*rho*B,rho*L),(ep**2*rho*L,rho*B,B,L)]:
        a,b,c,d = line
        assert sp.expand(a*c-ep**2*b*d) == 0
    assert sp.Matrix([[0,0,1],[0,-2,0],[1,0,0]]).det() == 2


if __name__ == '__main__':
    check()
    print("PASS: both ruling limits, all open AS conditions, and the rational tangent dimension 23.")
