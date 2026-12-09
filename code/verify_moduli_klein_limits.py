"""Confluent three-even charts, a four-commutator Sklyanin limit and tangent ranks."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


E = sp.eye(16)
def mixed(i,j,sign):
    return E[:,4*i+j]+sign*E[:,4*j+i]


def relations(vals,kind):
    comm = [mixed(0,3,-1),mixed(1,2,-1),mixed(2,3,-1)]
    if kind == 4:
        return sp.Matrix.hstack(*[mixed(i,j,-1) for i in (0,1) for j in (2,3)],
                                E[:,0]+E[:,10]+E[:,15],E[:,5]+E[:,10]+vals[0]*E[:,15])
    if kind == 2:
        A,B,C,D,F = vals
        M = sp.Matrix([[A,B,C],[B,C,D],[C,D,F]])
        S,T = M.inv()[:,2],M.inv()[:,0]
        assert B*D != C*C
        terms = [E[:,0],mixed(0,1,1),E[:,5]]
        net = [terms[i]+S[i]*E[:,10]+T[i]*E[:,15] for i in range(3)]
    else:
        A,B,C,D,F,H,G = vals
        M = sp.Matrix([[A,B,C],[B,D,0],[C,0,F]])
        R = M.inv()*sp.Matrix([D,H,0])
        T = M.inv()*sp.Matrix([F,0,G])
        assert C*G != F*F and (R.T*M*T)[0] != 0
        terms = [E[:,0],mixed(0,1,1),mixed(0,2,1)+E[:,15]]
        net = [terms[i]+R[i]*E[:,5]+T[i]*E[:,10] for i in range(3)]
    return sp.Matrix.hstack(*comm,*net)


def limits():
    s = sp.Symbol('s')
    A,B,C,D = sp.symbols('A B C D',commutative=False)
    a,b,c,d = sp.symbols('a b c d',commutative=False)
    p,q,u,v,w,P,Q,R,S,T = sp.symbols('p q u v w P Q R S T')
    sym = lambda x,y:x*y+y*x
    comm = lambda x,y:x*y-y*x
    net = -p*A*A-q*sym(A,C)+q*D*D+p*sym(B,D)+u*B*B+v*sym(B,C)+w*C*C
    for scaled,coeff,expected in [
        ((d,s*a,s*b,c),(-T,S,P/s**2,Q/s**2,R/s**2),
         P*a*a+Q*sym(a,b)+R*b*b+S*c*c+T*d*d),
        ((d,-a,s*b,c),(-S,T,P,-Q/s,R/s**2),
         P*a*a+Q*sym(a,b)+R*b*b+S*sym(a,c)+T*c*c+S*d*d)]:
        sub = dict(zip((A,B,C,D,p,q,u,v,w),scaled+coeff))
        assert (net.subs(sub,simultaneous=True).expand().subs(s,0)-expected).expand() == 0
        assert ((comm(A,D)-comm(B,C)).subs(sub,simultaneous=True).subs(s,0)-comm(d,c)).expand() == 0
    pu,pp,pq,qq,qw = sp.symbols('pu pp pq qq qw')
    hankel = lambda x,y:sp.Matrix([[-x,-pp,-pq],[-pp,-pq,-qq],[-pq,-qq,y]]).det()
    assert sp.expand(s**4*hankel(pu/s**2,qw/s**2)).subs(s,0) == pu*pq*qw
    assert sp.expand(sp.expand(s**2*hankel(pu,qw/s**2)).subs(s,0)-qw*(pq*pu-pp**2)) == 0
    alpha,beta = sp.symbols('alpha beta')
    aa,bb = alpha*s*s,beta*s*s
    cc = -(aa+bb)/(1+aa*bb)
    omega1 = sp.Matrix([-s*s,1,1,1])
    omega2 = sp.Matrix([0,1,(1+aa)/(1-bb),(1-aa)/(1+cc)])
    assert ((omega2-omega1)/s**2).applyfunc(sp.cancel).subs(s,0) == sp.Matrix([1,0,alpha+beta,beta])
    first = [(comm(s*a,b)-aa*sym(c,d))/s,sym(s*a,b)-comm(c,d),
             (comm(s*a,c)-bb*sym(d,b))/s,sym(s*a,c)-comm(d,b)]
    expected = [comm(a,b),-comm(c,d),comm(a,c),-comm(d,b)]
    assert all((expr.expand().subs(s,0)-target).expand()==0 for expr,target in zip(first,expected))


if __name__ == '__main__':
    limits()
    for kind,values,rk in [(2,(2,3,5,7,17),40),(3,(3,5,7,11,13,17,19),40),(4,(3,),43)]:
        R = DomainMatrix.from_Matrix(relations(values,kind)).convert_to(sp.QQ)
        assert theta_ranks(R) == (44,rk)
    print("PASS: all three specializations and the rational tangent dimensions 20, 20, 17.")
