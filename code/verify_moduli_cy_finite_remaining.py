"""Exact boundary calculations for finite-projective Calabi--Yau algebras."""
import sympy as s
import verify_cy_one_commutator_square_split_lower_open as lo
import verify_cy_one_commutator_square_split_lower_single as ls
import verify_cy_one_commutator_square_split_lower_zero as lz
import verify_cy_one_commutator_square_split_cross_top as ct
import verify_cy_one_commutator_square_split_transverse as a12
import verify_cy_one_commutator_double_split_external_both as a22
from verify_moduli_nil22_retwists import theta_ranks
x=lo.x
def formula(S,T,H,K,Z,V):
 p,m=S+T,S-T;L=m/(K*p)
 c=s.cancel;e=c(V+K**2/S);f=c(V-K**2/T);d=c(K*p*Z-m*V-2*K**2)
 j=c(m*H*Z-p*V+K*m*T-2*K**2);n=c(H*K*d/T+f*j)
 X={}
 X[2]=c((Z**2+V/S)/e);X[6]=Z;X[8]=V;X[7]=c(-n/d);X[4]=c(-H*H/T+2*H*K*j/(T*d)+f*j*j/d**2)
 X[5]=c(L*(X[7]-H*Z)+V/K);X[1]=c(L*(X[5]-H*X[2]-S)+Z/K)
 X[3]=c(L*(X[4]-H*X[5]-H*T)+X[7]/K);X[0]=c(L*(X[3]-H*X[1])+(X[5]-m)/K)
 X.update({9:S,10:1,11:1,12:H,13:K,14:T})
 return {x[i]:v for i,v in X.items()}
def full_open_specialization():
 norm=lo.finite()
 params={lo.ss:1,lo.ww:1,lo.zz:1}
 X0={x:s.sympify(z).subs(params) for x,z in norm.items()}
 s0=X0[x[9]];t=s.Symbol('t');T=-2*t;p,m=s0+T,s0-T
 H=1/s.Integer(64)-p*p/4;K=1/s.Integer(64)-m*m/4
 u=-H
 S=s.Matrix([[-1,0,-1/u,0],[0,-u,0,-1],[-t,0,t/u,0],[0,-t*u,0,t]])
 ht=a12.B[:4,1:5].xreplace(X0)
 back=(-2*t*S.inv()*ht*S.inv().T).applyfunc(s.cancel)
 Z,V=back[1,3],back[3,3]

 tar=formula(s0,T,H,K,Z,V)
 nh=(-S*a22.B[:4,1:5].xreplace(tar)*S.T/(2*t)).applyfunc(s.cancel)
 diff=(nh-ht).applyfunc(lambda e:s.limit(e,t,0))
 assert diff.is_zero_matrix
 assert theta_ranks(lo.R.xreplace(X0).to_DM().convert_to(s.QQ)) == (44,41)

 # Include the two external wedge columns and the extra quadratic row.
 scale=-2*t
 S5=s.diag(S,s.Integer(1))
 E6=s.diag(scale,S,s.Integer(1))
 mixed=(S5*a22.B.xreplace(tar)*E6.T/scale).applyfunc(s.cancel)
 assert (mixed.applyfunc(lambda f:s.limit(f,t,0))-a12.B.xreplace(X0)).is_zero_matrix
 assert all(val.subs(params)!=0 for val in [lo.D0,lo.Fminus,lo.Fplus])
 assert (S*a12.A*S.T-scale*a12.A).applyfunc(s.cancel).is_zero_matrix
 assert (E6*(a12.C+a12.J/8)*E6.T-scale*(a12.C+a12.J/8)).applyfunc(s.cancel).is_zero_matrix


def lower_boundaries():
    t,h=s.symbols('t h',nonzero=True)
    full=lo.finite()
    for ep in (1,-1):
        target=ls.finite(ep)
        substitution={lo.ss:-s.Rational(ep,4),lo.zz:ls.ee}
        assert all(s.cancel(s.sympify(full[j]).subs(substitution)-target[j])==0 for j in x)
    ss,k=lo.ss,lo.k
    # Along this arc the limit of the coefficient x3 is h.
    z1=16*k**4*(ss*h+2)
    source={lo.ww:-1/k+t,lo.zz:-k**2+t*z1}
    vals={j:s.cancel(s.sympify(v).subs(source)) for j,v in full.items()}
    y=vals[x[0]]
    weights=[1/y,1/y,1/y,1,y,1,1,y,y,1,1/y,1/y,1,1,1/y]
    target={j:s.sympify(v).subs(lz.hh,h) for j,v in lz.normal().items()}
    for j,weight in zip(x,weights):
        val=s.cancel(vals[j]*weight)
        assert s.cancel(val.subs(t,0)-target[j])==0

    # The rational conic avoids a choice of square-root expansion at t=0.
    u=s.Symbol('u')
    sh=(1+u**2)/(4*(1-u**2));t=u/(4*(1-u**2))
    assert s.cancel(sh**2/4-s.Rational(1,64)-t**2)==0
    theta=ct.theta
    y=t**4/theta
    L=s.Matrix([[1,y/t],[0,y]])
    S=s.kronecker_product(L,s.diag(t,1/t));E=s.diag(y,S,1)
    vals={j:s.cancel(s.sympify(v).subs({lz.ss:sh,lz.hh:-theta/t**3}))
          for j,v in lz.normal().items()}
    bt=(s.diag(S,1)*a12.B.xreplace(vals)*E.T/y).applyfunc(s.cancel)
    assert (bt.subs(u,0)-a12.B.xreplace(ct.normal())).applyfunc(s.cancel).is_zero_matrix


if __name__ == '__main__':
    full_open_specialization()
    lower_boundaries()
    print('finite CY final crossed charts and full tangent verified')
