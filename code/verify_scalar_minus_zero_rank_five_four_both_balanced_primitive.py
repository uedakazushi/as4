"""Ordinary nonresonant primitive ratio with arbitrary unequal mixed ratio."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    A,B,J,Jp,R,a,b,c,d,den,eta,f,g,general,h,i,k,l,m,o,p,q,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import I,check_growth,check_planes,vector
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table

v,H,U = sp.symbols("v H U")
field = GaussianMultivariateFunctionField(v,H,U)
mixed = v**2
K0,h0 = mixed+1,mixed-1
alpha = (v+1)*H-v+1
beta0 = (v-1)*H+v+1
qa = (2+h0*(H-1/H)/(2*v))/K0
time = 2*(I-1)*K0/(h0*(H+1/H))
L = (I-1)/(2*time)
divisors = [(H-I)*U+H+I,(H+I)*U+H-I,
            ((v-1)*(H**2-1)+2*(v+1)*H)*U+(v-1)*(H**2+1),
            (v+1)*(H**2+1)*U+(v+1)*(H**2-1)-2*(v-1)*H]


def coefficients(coord):
    n = L*(coord-1/coord)/2
    iv = mixed*qa/2+I*v*L*(coord+1/coord)/2
    pv = sp.S.Half+I*n
    mv = (1+I)*qa/2-I*iv/mixed
    scaled = {a:1-pv,b:mixed*mv,c:qa-iv/mixed,d:sp.S.Half+n,g:mixed*pv,
              i:iv,l:(1-pv)/mixed,m:mv,p:pv}
    return {R:I,k:mixed,t:time,u:K0/time,f:1,o:1,r:1,beta:time**2*qa/K0,
            gamma:time**2*mixed*qa/K0,**{key:sp.factor(time*w) for key,w in scaled.items()}}


def vectors():
    x,y,P,Q = sp.eye(4).tolist()
    z,partner = [0,0,v,1],[0,0,-v,1]
    w1 = [2*H*(1-I)*alpha/((H+1)*(H**2+1)*h0),0,v*(H-1)/(H+1),1]
    w2 = [(1-I)*beta0/(v*(H**2+1)*h0),H*(1-I)*alpha/((H**2+1)*h0),1,0]
    return x,y,P,Q,z,partner,w1,w2


def parameters():
    sub = {R:I,k:mixed,q:qa}
    vals = coefficients(U)
    y = (I-1)/time
    for w in [den.xreplace(sub)-y**2,K0*y+v*(K0*qa-2)-h0*H,
              qa- alpha*beta0/(2*v*H*K0),A.xreplace(sub)/(2*B.xreplace(sub))+mixed,
              (eta.xreplace(sub)-mixed*qa),J.xreplace(sub)+2*mixed*(K0*qa-2),
              Jp.xreplace(sub)+2*(K0*qa-2)]:
        assert sp.factor(w)==0
    conic,graph = general()
    scaled = {key:sp.factor(vals[key]/time) for key in (a,b,c,d,g,i,l,m,p)}
    inputs = {**sub,d:scaled[d],i:scaled[i]}
    assert sp.factor(conic.xreplace(inputs))==0
    for key,w in graph.items():
        assert sp.factor(w.xreplace(inputs)-scaled[key])==0
    for change,factor,sign in [({v:-v,H:1/H,U:-1/U},1,1),
                               ({v:1/v,H:1/H,U:-U},mixed,-1)]:
        assert sp.factor(qa.xreplace(change)-factor*qa)==0
        assert sp.factor(time.xreplace(change)-sign*time)==0
        assert sp.factor(scaled[d].xreplace(change)-scaled[d])==0
        assert sp.factor(scaled[i].xreplace(change)-scaled[i]/factor)==0


def geometry():
    cols = table(coefficients(U),field)
    blocks = [[U+I,(U-I)/v,I*v*(U-I),I*(U+I)],
              [U-I,I*v*(U+I),(U+I)/v,I*(U-I)]]
    check_planes(field,cols,vectors(),blocks,[-4*U,4*U])
    x,y,_,_,z,partner,_,_ = vectors()
    for equation,pt,other in zip(divisors,[x,y,z,partner],[None,None,partner,z]):
        root = sp.factor(-equation.subs(U,0)/equation.diff(U))
        cols = table(coefficients(root),field)
        check_growth(field,cols,vector(pt,field),vector(other,field) if other else None)


if __name__=="__main__":
    parameters()
    geometry()
    print("PASS: every ordinary primitive-ratio sheet, exchanges, four planes and four growth graphs")
