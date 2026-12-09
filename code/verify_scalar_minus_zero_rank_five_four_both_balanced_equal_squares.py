"""Ordinary balanced equal nonzero squares at unequal mixed ratio."""
from functools import lru_cache

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    R,d,f,general,i,k,o,q,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth,check_planes,vector
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table

V,U = sp.symbols("V U")
middle = (R**2+1)*(V**2+1)
positive,negative = middle+4*R*V,middle-4*R*V
numer,denom = middle-4*V**2,middle-4*R**2
mixed = numer/denom
square = (R**2+1)*(V**2-1)/((R**2-1)*(V**2+1))
time = (R-1)**2*(R+1)*(V**2+1)/(2*(R**2-V**2))
scale = (R**2-V**2)/(2*(R**2-1)**2*(V**2+1))
fx = (V+1)*U+(V-1)*negative
fy = (V-1)*U+(V+1)*positive
fz = (R+V)*(V+1)*(R*V+1)*U-(R-V)*(V-1)*(R*V-1)*positive
field = GaussianMultivariateFunctionField(R,V,U)


@lru_cache(maxsize=4)
def coefficients(coord):
    product = positive*negative
    dv = sp.S.Half+scale*(coord-product/coord)/(2*V)
    iv = square/2+scale*((R**2+1)*(V**2-1)+(coord+product/coord)/2)
    sub = {k:mixed,q:square,d:sp.factor(dv),i:sp.factor(iv)}
    _,graph = general()
    native_square = sp.factor(time**2*square/(mixed+1))
    return {R:R,k:mixed,t:time,u:(mixed+1)/time,f:1,o:1,r:1,beta:native_square,gamma:native_square,
            d:time*sub[d],i:time*sub[i],**{key:sp.factor(time*w.xreplace(sub)) for key,w in graph.items()}}


def vectors():
    x,y,P,Q = sp.eye(4).tolist()
    z,partner = [0,0,1,1],[0,0,-1,1]
    extra = [-(R-1)*denom/(4*(R**2-V**2)),-(R-1)*middle/(4*(R**2-V**2)),1,0]
    return x,y,P,Q,z,partner,partner,extra


def parameters():
    factors = (fx,fy,fz)
    targets = (4*V*(R+1)**2*(V**2+1),
               -2*V*(R**2-1)**2*(V**2-1)*(V**2+1),
               -2*V*(R+1)**2*(V**2+1)*positive)
    from itertools import combinations
    for (a,b),v in zip(combinations(factors,2),targets):
        assert sp.factor(sp.resultant(a,b,U)-v)==0
    deck = {V:-V,U:positive*negative/U}
    column = {R:1/R,V:1/V,U:-U/(R**2*V**2)}
    for action,weights in [(deck,[-positive/U,-negative/U,-negative/U]),
                           (column,[-1/(R**2*V**3),1/(R**2*V**3),-1/(R**4*V**5)])]:
        for w,weight in zip(factors,weights):
            assert sp.factor(w.xreplace(action)-weight*w)==0
    assert sp.factor(time.xreplace(column)+time/R)==0
    assert sp.factor((scale*U).xreplace(column)-scale*U/V**2)==0
    assert sp.factor((scale*U).xreplace(deck)-scale*positive*negative/U)==0


def geometry():
    cols = table(coefficients(U),field)
    m = -denom/positive
    blocks = [[U+negative,m*(U+positive),V*(U-negative),m*V*(U-positive)],
              [U-negative,V*(U+negative),m*(U-positive),m*V*(U+positive)]]
    dets = [a*d-b*c for a,b,c,d in blocks]
    assert sp.factor(dets[0]-2*m*V*(negative-positive)*U)==0
    assert sp.factor(sum(dets))==0
    check_planes(field,cols,vectors(),blocks,dets)
    x,y,_,_,z,other,_,_ = vectors()
    for factor,pt,partner in [(fx,x,None),(fy,y,None),(fz,z,other)]:
        root = sp.factor(-factor.subs(U,0)/factor.diff(U))
        cols = table(coefficients(root),field)
        check_growth(field,cols,vector(pt,field),None if partner is None else vector(partner,field))


if __name__=="__main__":
    parameters()
    geometry()
    print("PASS: equal-square base, graded exchanges, four Koszul planes and three disjoint growth graphs")
