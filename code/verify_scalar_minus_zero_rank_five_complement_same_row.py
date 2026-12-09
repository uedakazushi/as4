"""Two nonzero mixed entries along one isotropic factor of the eigenform."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    residual,kernel,reduce_matrix,exact,native_columns,check_dimension,
    R,beta,gamma,a,b,c,d,f,g,i,k,l,m,o,p,r,t,u,
)

off = sp.Matrix([[0,1],[1,0]])
base = {a:0,b:0,g:0,f:0,k:0,o:1,r:1}
z,y = sp.symbols("z y")


def native(ratio, values, params):
    V = native_columns(off,values[beta],values[gamma],ratio,{**base,**values},params)
    check_dimension(V,FractionField(params),3,21)


def eliminate_a(H):
    eq = [sp.cancel(H[row,col]/a) for row in (1,2) for col in (0,1)]
    for self_pair in (0,1):
        vec = sp.Matrix([sp.factor(e.subs(u,self_pair)) for e in eq])
        assert reduce_matrix(vec,{c:d/R,t:gamma*self_pair,beta:gamma}).is_zero_matrix
        if self_pair:
            mat = vec[:3,:].jacobian([c,t,beta])
            exact(mat.det(),2*R*(R+1)/(R-1))
        else:
            exact(vec[:2,:].jacobian([c,t]).det(),(R-1)*(R+1))
        exact(vec[0].subs(R,-1),t-beta*self_pair)
        exact(vec[-1].subs(R,-1),t-gamma*self_pair)
    exact(H[0,4].subs({c:d/R,beta:gamma,t:gamma*u}).factor(),1-R)


def zero_pair(H):
    H = H.subs(u,0)
    exact(H[0,4].subs(d,R*c-z).expand(),1-R-t*z/R)
    N = reduce_matrix(H,{d:R*c-z,t:-R*(R-1)/z})
    exact(N[3,5]*R*z, R**3+(R**2-1)*c*z-R*z**2)
    exact(N[1,4]*z**2,c*(R-1)**2*(-R**2-R*c*z+z**2))
    exact((N[4,5]*R*z).subs(c,0).expand().subs(z**2,R**2),-R*(R-1)*(R+1)**2)
    for sign in (1,-1):
        V = reduce_matrix(N,{c:0,z:sign,R:-1})
        vals = {l:-sign*beta/2,m:-sign*(beta+gamma)/4,p:-sign*gamma/2}
        assert sp.factor(sp.Matrix([V[3,4],V[4,4],V[4,3]]).jacobian([l,m,p]).det()) != 0
        assert reduce_matrix(V,vals).is_zero_matrix
        native(-1,{**vals,u:0,c:0,d:-sign,i:0,t:-2*sign,beta:beta,gamma:gamma},[beta,gamma])


def one_pair(H):
    H = H.subs(u,1)
    dv = R*c-R*(t-beta)/(R-1)
    gv = ((R-1)**2+t**2)/beta
    exact(H[0,5],(d-dv)/R)
    exact(H[0,4].subs(d,dv),beta*(gamma-gv)/(R-1))
    N = reduce_matrix(H,{d:dv,gamma:gv})
    F = (R-1)*c+beta
    exact((R-1)*N[1,5],F**2-(2*F-beta)*t)
    cv = beta*(y-1)/(R-1)
    tv = beta*y**2/(2*y-1)
    den = (R-1)**2*(2*y-1)**2
    Q = beta**2*(y-1)**2*(y**2-R**2)+den
    test = {c:cv,t:tv}
    exact(N[1,3].subs(test,simultaneous=True),y*Q/den)
    exact(N[2,5].subs(test,simultaneous=True),y*(Q+2*R*y*(R-1)*beta**2*(y-1)**2)/den)
    N = reduce_matrix(N,{c:-beta/(R-1),t:0})
    exact(N[3,5],-2*beta*(m-1)/(R-1))
    pp = 1-(R-1)**2*(l-1)/beta**2
    exact(N[3,3].subs(m,1),beta*(p-pp)/(R-1))
    assert reduce_matrix(N,{m:1,p:pp}).is_zero_matrix
    gv = (R-1)**2/beta
    native(R,{u:1,c:-beta/(R-1),d:0,t:0,i:R*gv/(R-1),l:l,m:1,p:pp,beta:beta,gamma:gv},[R,beta,l])


if __name__ == "__main__":
    axis,V = residual(off,sp.diag(beta,gamma),ratio=R)
    assert reduce_matrix(axis,kernel).is_zero_matrix
    V = reduce_matrix(V,kernel).subs({f:0,k:0,o:1,r:1})
    H = V[1:,:]-V[1:,2]*V[0,:]
    iv = (R+1)*d-R*c+R*(gamma-beta)*u/(R-1)
    assert sp.factor(sp.Matrix([H[0,0],H[0,1],H[0,3]]).jacobian([b,g,i]).det()) != 0
    H = reduce_matrix(H,{b:R*a,g:R**2*a,i:iv})
    assert all(H[0,j]==0 for j in (0,1,3))
    eliminate_a(H)
    H = H.subs(a,0)
    zero_pair(H)
    one_pair(H)
    print("PASS: every same-row lift exceeds the required cubic dimension")
