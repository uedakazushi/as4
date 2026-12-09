"""Schur identities, boundary smoothings and component rank for four odd sign relations."""
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks

I=sp.eye(2)
J=sp.Matrix([[0,1],[-1,0]])
P=sp.Matrix([[0,1],[1,0]])
D=sp.diag(1,-1)
Z=sp.diag(1,0)
kron=sp.kronecker_product
T=kron(J,J)


def blocks(p,k,l,x,y,amplitude=1):
    q=kron(x,J)+kron(J,y)
    r=-kron(x,J)+kron(J,y)
    c=amplitude*kron(J,k)-kron(p,l)
    return q,r,c


def schur(p,k,l,x,y,delta,amplitude=1):
    _,r,c=blocks(p,k,l,x,y,amplitude)
    return (delta*r+c.T*T*r*T*c).applyfunc(sp.factor)


def check_charts():
    a,b,d,u,v,t,z,h,w,delta=sp.symbols("a b d u v t z h w delta")
    x=sp.Matrix([[u,t],[t,v]])
    y=sp.Matrix([[z,h],[h,w]])
    k1,k2=sp.symbols("k1 k2")
    for k,l,replace in ((I,a*D,{h:-a*t,w:z}),(P,Z,{z:t,w:0}),(Z,P,{w:-2*t,h:0})):
        minor=(k+l).det()
        equations=schur(P,k,l,x,y,-minor)
        assert equations.subs(replace).applyfunc(sp.expand)==sp.zeros(4)
        rank=sp.linear_eq_to_matrix([sp.expand(i) for i in equations],(z,h,w,t))[0].rank()
        assert rank==2
    defect=schur(P,I,a*D,x,y,delta)
    assert sp.expand(defect[0,1]+u*(delta+1-a*a))==0
    assert sp.expand(defect[2,3]+v*(delta+1-a*a))==0
    non_sym=schur(P,I+J,a*(I-J),x,y,-2*(1+a*a))
    assert sp.factor(sp.linear_eq_to_matrix([non_sym[i,j] for i,j in ((0,2),(0,3),(1,2),(1,3))],
                                           (z,h,w,t))[0].det()) in (256*a*a*(1+a*a)**3,-256*a*a*(1+a*a)**3)
    for k,l in ((I,a*D),(P,sp.diag(1,b)),(sp.diag(1,b),P),(sp.diag(k1,k2),P)):
        fixed=l*J*k-k*J*l
        y0=z*k-t*fixed/(2*k.det())
        assert schur(P,k,l,x,y0,-(k+l).det())==sp.zeros(4)
    # At k=diag(1,b), the pole in the multiple of k cancels exactly.
    k=sp.diag(1,b)
    assert ((z-t/b)*k-t*(P*J*k-k*J*P)/(2*b)).applyfunc(sp.cancel)==sp.diag(z,b*z-2*t)
    # Restore a nonsingular pure U factor on the square and Ore charts.
    eps=sp.Symbol("eps")
    h0=a*(v+eps*u)/2
    y0=sp.Matrix([[z,h0],[h0,z]])
    assert schur(sp.diag(1,eps),I,a*D,x,y0,-1-eps*a*a)==sp.zeros(4)
    # Create the missing pure U term on the one-sided V chart.
    k=sp.diag(k1,k2)
    shifted=sp.Matrix([[u,eps*t],[eps*t,v]])
    y0=z*k-t*(P*J*k-k*J*P)/(2*k.det())
    assert sp.factor(sp.Matrix.hstack(k.diagonal().T,((P*J*k-k*J*P)/(2*k.det())).diagonal().T).det())!=0
    assert schur(P,k,P,shifted,y0,-eps**2*k.det()-P.det(),eps)==sp.zeros(4)


def check_tangent():
    # PBW point a=2,t=1,z=u=0,v=1.
    k,l=I,2*D
    q,r,c=blocks(P,k,l,sp.Matrix([[0,1],[1,1]]),-2*P)
    odd=q.row_join(c).col_join((-c.T).row_join(r))
    uwords=[0,1,4,5]
    vwords=[10,11,14,15]
    mixed=list(product((0,1),(2,3)))
    mixedwords=[4*i+j for i,j in mixed]+[4*j+i for i,j in mixed]
    basis=sp.eye(16)
    m=sp.Matrix.hstack(basis[:,uwords]*J.reshape(4,1)+basis[:,vwords]*l.reshape(4,1),
                        basis[:,uwords]*P.reshape(4,1)+basis[:,vwords]*k.reshape(4,1),
                        basis[:,mixedwords]*odd[:,odd.rref()[1]])
    assert theta_ranks(DomainMatrix.from_Matrix(m).convert_to(sp.GF(97)))==(44,42)


if __name__=="__main__":
    check_charts()
    check_tangent()
    print("PASS symmetric and asymmetric charts, three boundary Schur identities, PBW rank (44,42).")
