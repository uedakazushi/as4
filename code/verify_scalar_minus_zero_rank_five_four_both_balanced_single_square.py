"""Ordinary balanced chart with exactly one nonzero square, away from k=1."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    A,B,J,Jp,K,R,d,eta,f,general,i,k,o,q,r,t,time_squared,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth,check_planes,vector
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_both_balanced_torus import center,product

I = sp.I
V,U = sp.symbols("V U")
sine,cosine = (V-1/V)/2,(V+1/V)/2
mixed = sp.factor((R+sine)/(R-sine))
square = sp.factor((R**2+1)*(mixed+1)/(2*R**2*mixed))
time = I*R*(R-1)
slope = sp.factor((R+sine)/cosine)
ratio = (R+1)/(R-1)
P1 = (ratio*V**2-1/ratio)/(V**2+1)
P2 = (V**2/ratio-ratio)/(V**2+1)
mid = -V*(R**2+1)*slope/(R*(R**2-1)*(V**2+1))
mult = -(R-sine)/(R+sine)*((R-1)*V-(R+1))/((R+1)*V-(R-1))
roots = (P2/V,-V*P1,-1+(ratio+1/ratio)*V/(V**2+1))


def base_identities():
    sub = {k:mixed,q:square}
    neg,pos = 2*R*V-V**2+1,2*R*V+V**2-1
    left,right = (R-1)*V,(R+1)*V
    for val,target in [
        (eta,0),(time_squared,time**2),(A/(2*B),slope**2),
        (center,mid),(product,-(slope/(2*R))**2*P1*P2),
        (J,2*pos*(right-R+1)*(left+R+1)/neg**2),
        (Jp,-2*(left-R-1)*(right+R-1)/pos),
    ]:
        assert sp.factor(val.xreplace(sub)-target)==0
    assert sp.factor(P1-P2-4*R/(R**2-1))==0
    assert sp.factor(sine-R*(mixed-1)/(mixed+1))==0
    assert sp.factor(sine+cosine-V)==0
    deck = {V:-1/V,U:P1*P2/U}
    for val,target in [(mixed,mixed),(slope,-slope),(P1,-P2),(P2,-P1),(mid,mid)]:
        assert sp.factor(val.xreplace(deck)-target)==0
    for val in scaled(U):
        assert sp.factor(val.xreplace(deck)-val)==0


def scaled(coord):
    return (sp.S.Half+(coord+P1*P2/coord)/(4*R),
            mid+slope*(coord-P1*P2/coord)/(4*R))


def coefficients(coord):
    dv,iv = map(sp.factor,scaled(coord))
    sub = {k:mixed,q:square,d:dv,i:iv}
    _,graph = general()
    return {R:R,k:mixed,t:time,u:(mixed+1)/time,f:1,o:1,r:1,
            beta:sp.factor(time**2*square/(mixed+1)),gamma:0,d:time*dv,i:time*iv,
            **{key:sp.factor(time*w.xreplace(sub)) for key,w in graph.items()}}


def vectors():
    x,y,P,Q = sp.eye(4).tolist()
    w1 = [I*(R-1)*(R+I)*V*(R-sine)/(V-I)**2,0,-2*V*(R+sine)/(V-I)**2,1]
    w2 = [-I*(R-1)*(R-I)/(2*mixed),-I*(R-1)*(R+I)/2,1,0]
    return x,y,P,Q,Q,Q,w1,w2


def geometry():
    field = GaussianMultivariateFunctionField(R,V,U)
    cols = table(coefficients(U),field)
    blocks = [[U-I*P2,mult*(U-I*P1),slope*(U+I*P2),slope*mult*(U+I*P1)],
              [U+I*P2,slope*(U-I*P2),mult*(U+I*P1),slope*mult*(U-I*P1)]]
    dets = [a*d-b*c for a,b,c,d in blocks]
    assert sp.factor(dets[0]-2*I*slope*mult*(P1-P2)*U)==0
    assert sp.factor(sum(dets))==0
    check_planes(field,cols,vectors(),blocks,dets)
    for root,pt in zip(roots,(vectors()[0],vectors()[1],vectors()[3])):
        check_growth(field,table(coefficients(sp.factor(root)),field),vector(pt,field))


if __name__=="__main__":
    base_identities()
    geometry()
    print("PASS: rational square chart and exchanges, four planes and exponential growth on all three graphs")
