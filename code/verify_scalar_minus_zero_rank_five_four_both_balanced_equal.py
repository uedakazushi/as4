"""Equal mixed ratio: full ordinary balanced coefficient chart and growth boundaries."""
from itertools import product

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    K,R,a,b,c,d,eta,f,g,general,i,k,l,m,o,p,q,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank

I = sp.I
Y,U,s = sp.symbols("Y U s")
sheet = (1-Y**2)/(Y**2+R**2)
field = GaussianMultivariateFunctionField(R,Y,U)


def norm_polynomial(ratio,shift,coord):
    A = ratio**2*(shift+1)-1
    B = 2*ratio**2*shift+ratio**2-1
    return B*(A*coord**2+ratio**2*shift)+2*ratio*(2*ratio*shift*A-(ratio+1)**2)*coord


def divisor(y):
    return (R+y)*(R**2+y)*U+R*(y-1)*(R-y)


def inputs(primitive):
    # On the primitive chart the symbol Y stores the independent shift s.
    return (I,sp.S.One,Y) if primitive else (R,Y,sheet)


def coefficients(ratio,shift,coord):
    time = I*(ratio-1)/(ratio*shift)
    n = ratio**2*shift*(coord-1/coord)/(2*(ratio**2-1))
    iv = sp.S.Half-ratio**4*shift/(ratio**2-1)+ratio**3*shift*(coord+1/coord)/(2*(ratio**2-1))
    av,gv = sp.S.Half+n/ratio,sp.S.Half+ratio*n
    bv = (2*ratio**3*shift+ratio**2+2*ratio*iv-2*ratio-2*iv+1)/(2*ratio*(ratio-1))
    cv = (2*ratio**2*shift+ratio**2+2*iv-1)/(2*ratio**2)
    scaled = {a:av,b:bv,c:cv,d:sp.S.Half+n,g:gv,i:iv,l:av,m:bv,p:gv}
    return {R:ratio,k:1,t:time,u:2/time,f:1,o:1,r:1,beta:time**2*(1+shift)/2,
            gamma:time**2*(1-ratio**2*shift)/2,**{key:time*w for key,w in scaled.items()}}


def vectors(primitive):
    rr,yy,ss = inputs(primitive)
    x,y,P,Q = sp.eye(4).tolist()
    z,partner = [0,0,yy,1],[0,0,-yy,1]
    w1 = [-(rr-1)*(rr+I)/(2*rr*ss),0,-I*rr,1]
    if primitive:
        w2 = y
    else:
        w2 = [I*(rr-1)*(rr-I)*(rr-I*yy)/(2*rr*(yy**2-1)),
              I*(rr-1)*(rr+I)*(rr+I*yy)/(2*rr*(yy**2-1)),1,0]
    return x,y,P,Q,z,partner,w1,w2


def vector(seq,domain=field):
    return [domain.from_sympy(sp.factor(w)) for w in seq]


def geometry(primitive):
    rr,_,ss = inputs(primitive)
    cols = table(coefficients(rr,ss,U),field)
    blocks = [[U+I,U-I,rr*(U-I),rr*(U+I)],[U-I,rr*(U+I),U+I,rr*(U-I)]]
    check_planes(field,cols,vectors(primitive),blocks,[4*I*rr*U,-4*I*rr*U])


def check_planes(domain,cols,points,blocks,determinants):
    x,y,P,Q,z,partner,w1,w2 = [vector(pt,domain) for pt in points]
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    for pt,other in [(x,x),(y,y),(z,partner),(partner,z)]:
        for left in (True,False):
            assert all(not dot(other,col) for col in zip(*product_rows(cols,pt,left)))
    matrices = [product_rows(cols,first)+product_rows(cols,last) for first,last in planes]
    assert all(rank(mat,domain)==5 for mat in matrices)
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(cols,extra)
        assert rank(product_rows(cols,src)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],domain)==3
    for j,(block,ids) in enumerate(zip(blocks,[(8,9,12,13),(2,3,6,7)])):
        assert sp.expand(block[0]*block[3]-block[1]*block[2]-determinants[j])==0
        ker, = nullspace(matrices[j],domain)
        target = [domain.zero]*16
        for index,w in zip(ids,vector(block,domain)):
            target[index] = w
        actual = [dot(row,ker) for row in cols]
        assert actual[ids[0]]
        assert all(v*target[ids[0]]==w*actual[ids[0]] for v,w in zip(actual,target))


def growth(primitive,cyclic):
    rr,yy,ss = inputs(primitive)
    root = -ss/(ss+2) if primitive else -R*(Y-1)*(R-Y)/((R+Y)*(R**2+Y))
    cols = table(coefficients(rr,ss,root if cyclic else sp.S.NegativeOne),field)
    pt = vector([0,0,yy,1] if cyclic else [1,0,0,0])
    other = vector([0,0,-yy,1]) if cyclic else None
    check_growth(field,cols,pt,other)


def check_growth(domain,cols,pt,other=None):
    outgoing = nullspace(list(map(list,zip(*product_rows(cols,pt)))),domain)
    incoming = nullspace(list(map(list,zip(*product_rows(cols,pt,False)))),domain)
    assert len(outgoing)==len(incoming)==2
    rows = [[dot(w,col) for col in zip(*product_rows(cols,v))] for v,w in product(outgoing,incoming)]
    connections = nullspace(list(map(list,zip(*rows))),domain)
    if other is not None:
        block, = connections
        assert block[0]*block[3]-block[1]*block[2]
        for first,last in [(pt,other),(other,pt)]:
            assert all(not dot(last,col) for col in zip(*product_rows(cols,first)))
    else:
        assert len(connections)==2


def parameters():
    P = norm_polynomial(R,s,U)
    for value in [
        ((1+s)**2*divisor(Y)*divisor(-Y)).expand().subs(Y**2,(1-R**2*s)/(1+s))-(R**2+1)*P,
        P.xreplace({R:1/R,s:-R**2*s})-P/R**4,
        P.subs(R,I)-2*(U+1)*(s+1)*((s+2)*U+s),
        P.subs(s,-1)-(R**2+1)*(R-U)**2,
        P.subs(s,1/R**2)-(R**2+1)*(R*U-1)**2,
        sp.discriminant(P,U)-4*R**2*(R+1)**4*(1+s)*(1-R**2*s),
        P.subs(U,-1)-(R+1)**2*(R**2+1),
    ]:
        assert sp.factor(value)==0
    values = coefficients(R,s,U)
    scaled = {key:sp.factor(values[key]/values[t]) for key in (a,b,c,d,g,i,l,m,p)}
    conic,graph = general()
    sub = {k:1,q:1+s,d:scaled[d],i:scaled[i]}
    assert sp.factor(conic.xreplace(sub))==0
    for key,value in graph.items():
        assert sp.factor(value.xreplace(sub)-scaled[key])==0


if __name__=="__main__":
    parameters()
    for primitive in (True,False):
        geometry(primitive)
        for cyclic in (False,True):
            growth(primitive,cyclic)
    print("PASS: equal mixed conic data, four planes, all growth graphs and a square-root-free rank boundary")
