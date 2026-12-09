"""Rational ordinary balanced bases, smooth elliptic covers and all first-pair growth flags."""
from functools import lru_cache

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    A,B,J,Jp,K,R,d,eta,f,general,i,k,o,q,r,t,time_squared,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import native_table
from verify_scalar_minus_zero_rank_five_four_both_balanced_torus import center,product
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank

V,H,U,s,C = sp.symbols("V H U s C")
field = GaussianMultivariateFunctionField(R,V,H,U)


def circle(h):
    return 2*h/(1+h**2),(1-h**2)/(1+h**2)


def check_base():
    sn,cs = circle(H)
    M = (R**2+1)*V
    delta = (R**2+V**2)*s-M
    top,bottom = 2*V**2*s-M,2*R**2*s-M
    mixed = top/bottom
    a,b = (V*s-1)**2+R**2*(1-s**2),R**2*(V-s)**2+V**2*(1-s**2)
    square = -b/(V*delta)
    time = -(R-1)*delta/(C*s*(R**2-V**2))
    zeta = V*(R**2-V**2)*C/(2*(R**2-1)*delta)
    plus,minus = R**2+1+2*R*s,R**2+1-2*R*s
    sub = {k:mixed,q:square}
    def zero(w):
        num = sp.fraction(sp.factor(w))[0]
        assert sp.rem(num,C**2+s**2-1,C).expand()==0
    for expr,val in [
        (eta,-V*a/delta),(A/(2*B),V**2),(time_squared,time**2),
        (center,-zeta*(R**2+1)*C),(product,zeta**2*plus*minus),
        (J,2*V*s*(R**2-V**2)*minus*plus/bottom**2),(Jp,-2*s*(R**2-V**2)/V),
        ((R**2+1)*V*(k-1)/(2*(R**2*k-V**2)),s),
    ]:
        zero(expr.xreplace(sub)-val)
    zero(time*zeta+V/(2*s*(R+1)))
    for val in [sn**2+cs**2-1,sn/(1+cs)-H,
                sp.discriminant(a,V)+4*R**2*s**2*(1-s**2),
                sp.discriminant(b,V)+4*R**2*s**2*(1-s**2),
                sp.resultant(a,b,V)-(R**2+1)**2*(1-s**2)**2*plus*minus]:
        zero(val)


@lru_cache(maxsize=1)
def graph_evaluator():
    # Use the same seven conic coordinates as the specialization-safe native graph.
    # All rational constants in this graph have denominators which are powers of two.
    _,graph = general()
    assert all(int(c.q) & (int(c.q)-1)==0 for expr in graph.values() for c in expr.atoms(sp.Rational))
    return tuple(graph),sp.lambdify((R,k,q,d,i),list(graph.values()),modules="math",cse=True)


def coefficients(rr,vv,h,coord,domain=field):
    sn,cs = circle(h)
    M = (rr**2+1)*vv
    delta = (rr**2+vv**2)*sn-M
    mixed = (2*vv**2*sn-M)/(2*rr**2*sn-M)
    square = -(rr**2*(vv-sn)**2+vv**2*cs**2)/(vv*delta)
    other = -vv*((vv*sn-1)**2+rr**2*cs**2)/delta
    time = -(rr-1)*delta/(cs*sn*(rr**2-vv**2))
    zeta = vv*(rr**2-vv**2)*cs/(2*(rr**2-1)*delta)
    plus,minus = rr**2+1+2*rr*sn,rr**2+1-2*rr*sn
    n = zeta*(coord-plus*minus/coord)/(2*vv)
    shift = zeta*(-(rr**2+1)*cs+(coord+plus*minus/coord)/2)
    dv,iv = domain.one/2+n,other/2+shift
    names,evaluate = graph_evaluator()
    return {R:rr,t:time,u:(mixed+1)/time,f:domain.one,k:mixed,o:domain.one,r:domain.one,
            beta:time**2*square/(mixed+1),gamma:time**2*other/(mixed+1),d:time*dv,i:time*iv,
            **{key:time*val for key,val in zip(names,evaluate(rr,mixed,square,dv,iv))}}


def check_first_pair():
    rr,vv,h,coord = map(field,(R,V,H,U))
    sn,cs = circle(h)
    plus,minus = rr**2+1+2*rr*sn,rr**2+1-2*rr*sn
    fx,fy = (h+1)*coord+(h-1)*minus,(h-1)*coord+(h+1)*plus
    assert (h+1)**2*plus-(h-1)**2*minus==4*h*(rr+1)**2
    ell = (rr**2+1)*vv-2*rr**2*sn
    cols = native_table(coefficients(rr,vv,h,coord),field)
    x,y,P,Q = ([field(a) for a in row] for row in sp.eye(4).tolist())
    w = [(rr-1)*(h*vv-1)*ell/(2*sn*cs*(rr**2-vv**2)),field.zero,-h*vv,field.one]
    m = -ell/(vv*plus)
    blocks = [[coord-minus,m*(coord-plus),vv*(coord+minus),vv*m*(coord+plus)],
              [coord+minus,vv*(coord-minus),m*(coord+plus),vv*m*(coord-plus)]]
    for a0,b0,ids,block,sign in [(x,y,(8,9,12,13),blocks[0],1),(P,Q,(2,3,6,7),blocks[1],-1)]:
        ker, = nullspace(product_rows(cols,a0)+product_rows(cols,b0),field)
        tensor = [dot(row,ker) for row in cols]
        assert tensor[ids[0]] and all(not tensor[j] for j in range(16) if j not in ids)
        assert all(tensor[j]*block[0]==val*tensor[ids[0]] for j,val in zip(ids,block))
        assert block[0]*block[3]-block[1]*block[2]==sign*2*vv*m*(plus-minus)*coord
    for src,extra,plane in [(x,y,(y,w)),(y,w,(P,Q))]:
        rows = product_rows(cols,extra)
        assert rank(product_rows(cols,src)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],field)==3
    factor = -(rr**2-vv**2)/(4*h*coord*(rr-1)*(rr+1)**2)
    for pt,rows,inds,det,root in [
        (x,(1,2,3),(0,1,5),factor*vv**2*minus*plus**2*fx**2/ell**3,-(h-1)*minus/(h+1)),
        (y,(0,2,3),(2,3,5),factor*ell*fy**2/(vv**2*plus),-(h+1)*plus/(h-1)),
    ]:
        for left in (True,False):
            mat = product_rows(cols,pt,left)
            assert all(not dot(pt,col) for col in zip(*mat))
            (a,b,c),(d,e,f),(g,i,j) = ([mat[row][col] for col in inds] for row in rows)
            assert a*(e*j-f*i)-b*(d*j-f*g)+c*(d*i-e*g)==8*det
        check_growth(field,native_table(coefficients(rr,vv,h,root),field),pt)


if __name__=="__main__":
    check_base()
    check_first_pair()
    print("PASS: rational ordinary base, elliptic branch divisor, both pure blocks and both universal growth graphs")
