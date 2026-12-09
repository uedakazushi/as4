"""Regularity and growth on the two projection poles of the balanced conics."""
from itertools import product

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    J,K,R,a,b,c,d,eta,exception,f,g,h,i,k,l,m,o,off,p,q,r,special,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma,native_tensor
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank

I = sp.I
Y,Z = sp.symbols("Y Z")
numer = (R**2+1)*Y**2+R**2-3
delta = (3*R**2-1)*Y**2-R**2-1
mixed = -numer/delta
ell = (R-I)*Y-I*R+1
v = R**2*Y**2-1
field = GaussianMultivariateFunctionField(R,Y,Z)


def sqpar():
    halfwidth = R*h/2
    pc = (R**2*k**2-1)/((R**2-1)*K)
    mc = -(R**2*k**2-2*R**2*k-R**2+k**2+2*k-1)/(2*k*(R**2-1)*K)
    pm = {p:pc+halfwidth*(Z-1/Z)/2,m:mc-halfwidth*(Z+1/Z)/(2*R*k)}
    _,graph = special()
    coord = {**pm,**{key:sp.factor(w.xreplace(pm)) for key,w in graph.items()}}
    time = 2*I*R*K/((R+1)*h)
    vals = {R:R,k:k,t:time,u:K/time,f:1,o:1,r:1,
            beta:time**2*exception/K,gamma:time**2*eta.subs(q,exception)/K,
            **{key:time*w for key,w in coord.items()}}
    return {key:sp.factor(sp.sympify(w).subs(k,mixed)) for key,w in vals.items()}


def vectors():
    x,y,P,Q = sp.eye(4).tolist()
    z,partner = [0,0,R*mixed*Y,1],[0,0,-R*mixed*Y,1]
    w1 = [R*(R-1)*((R+I)**2*Y**2-(I*R+1)**2)/(2*(R+I)*v),0,
          I*R*(R-I)*mixed/(R+I),1]
    w2 = [(R-1)*ell/(2*mixed*v),(R-1)*delta/(2*v*ell),1,0]
    return x,y,P,Q,z,partner,w1,w2


def vector(seq):
    return [field.from_sympy(sp.factor(w)) for w in seq]


def geometry():
    cols = table(sqpar(),field)
    x,y,P,Q,z,partner,w1,w2 = map(vector,vectors())
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for pt,other in [(x,x),(y,y),(z,partner),(partner,z)]:
        left = product_rows(cols,pt)
        assert all(not dot(other,col) for col in zip(*left))
        matrices.extend([left,product_rows(cols,pt,False)])
    for first,last in planes:
        mat = product_rows(cols,first)+product_rows(cols,last)
        assert rank(mat,field)==5
        matrices.append(mat)
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(cols,extra)
        assert rank(product_rows(cols,src)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],field)==3
    K0 = mixed+1
    blocks = [[1,-K0*(1-I/Z)/(2*mixed),-R*mixed,R*K0*(1+I/Z)/2],
              [1,-R*mixed,-K0*(1+I/Z)/(2*mixed),R*K0*(1-I/Z)/2]]
    for j,(block,ids) in enumerate(zip(blocks,[(8,9,12,13),(2,3,6,7)])):
        assert sp.factor(block[0]*block[3]-block[1]*block[2]-(-1)**j*I*R*K0/Z)==0
        normalized = vector(block)
        ker, = nullspace(matrices[8+j],field)
        tensor = [dot(row,ker) for row in cols]
        assert tensor[ids[0]]
        for index,w in enumerate(tensor):
            assert w==tensor[ids[0]]*normalized[ids.index(index)] if index in ids else not w


def growth(cyclic):
    root = -(R**2-1)*(Y+1)**2/(2*(R-Y)*(R*Y-1)) if cyclic else -(R+1)/(R-1)
    cols = table({key:sp.factor(w.subs(Z,root)) for key,w in sqpar().items()},field)
    _,y,_,_,z,partner,_,_ = map(vector,vectors())
    pt,other = (z,partner) if cyclic else (y,y)
    outgoing = nullspace(list(map(list,zip(*product_rows(cols,pt)))),field)
    incoming = nullspace(list(map(list,zip(*product_rows(cols,pt,False)))),field)
    assert len(outgoing)==len(incoming)==2
    rows = [[dot(last,col) for col in zip(*product_rows(cols,first))] for first,last in product(outgoing,incoming)]
    blocks = nullspace(list(map(list,zip(*rows))),field)
    if cyclic:
        block, = blocks
        assert block[0]*block[3]-block[1]*block[2]
        for first,last in [(pt,other),(other,pt)]:
            assert all(not dot(last,col) for col in zip(*product_rows(cols,first)))
    else:
        assert len(blocks)==2


def exchanges():
    vals = {t:t,u:K/t,k:k,beta:t**2*q/K,gamma:t**2*eta/K,f:1,o:1,r:1}
    coords = (a,b,c,d,g,i,l,m,p)
    native = native_tensor(off,vals[beta],vals[gamma],R,{**vals,**{x:t*x for x in coords}})
    change = {R:1/R,k:1/k,q:eta,t:-t/R,a:g/k,b:b/k,c:i,d:d,g:a/k,i:c,l:k*p,m:k*m,p:k*l}
    assert (exchange(native,[0,1,3,2],[-R/k,-R,1,1],-R)-native.xreplace(change)).applyfunc(sp.cancel).is_zero_matrix
    assert sp.factor(J.xreplace(change)+J/(R**2*k**2))==0
    assert sp.factor(eta.xreplace(change)-q)==0
    assert sp.factor((eta.subs(q,exception)-R**2*k**2*Y**2*exception).subs(k,mixed))==0
    assert sp.factor((3*R**2-1)*(3-R**2)-(R**2+1)**2+4*(R**2-1)**2)==0
    assert sp.factor((mixed-1)*delta+4*v)==0
    assert sp.factor((mixed+1)*delta-2*(R**2-1)*(Y**2-1))==0


if __name__=="__main__":
    exchanges()
    geometry()
    for cyclic in (False,True):
        growth(cyclic)
    print("PASS: conic projection pole geometry, conjugate signs, three growth divisors and column exchange")
