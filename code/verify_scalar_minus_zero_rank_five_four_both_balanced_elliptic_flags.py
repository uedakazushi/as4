"""The second-pair growth divisor, its special fibers and a dense regular open."""
from functools import lru_cache
from itertools import product

import sympy as sp

from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth
from verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base import (
    H,R,U,V,circle,coefficients,field,native_table,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,product_rows,rank


def data(rr,vv,h):
    sn,cs = circle(h)
    a,b = rr*(vv-sn),1-vv*sn
    P,Q = b**2+rr**2*cs**2,a**2+vv**2*cs**2
    T,L = vv**2-2*vv*sn+1,rr**2+1+2*rr*sn
    A = cs*(rr+vv)*(b-a)*(Q-P)
    B = 2*L*(rr*T*(P+Q)+2*P*Q)
    G = cs*(rr-vv)*(a+b)*(Q-P)*L**2
    return a,b,P,Q,T,L,A,B,G


def identities():
    sn,cs = circle(H)
    a,b,P,Q,T,L,A,B,G = data(R,V,H)
    D = (R**2+V**2)*sn-(R**2+1)*V
    n,den = 2*V**2*sn-(R**2+1)*V,2*R**2*sn-(R**2+1)*V
    J1 = H*(H**2+1)*(R**2+1)-4*H*R**2+V*((H**2+1)*(R**2+1)-4*H**2)
    J2 = (H**2+1)*(R**2+1)*(H*V+1)-4*H**2*R**2-4*H*V
    assert sp.factor((V**2*P-Q)*(1+H**2)**2-4*H*(H-V)*(R**2-V**2)*(H*V-1))==0
    assert sp.factor((V**2*P*den**2-n**2*Q)*(1+H**2)**4+4*H*V**2*(R**2-V**2)*J1*J2)==0
    base_factor = -(H**2-1)*(R+1)**2*(H**2+1)*D/(H*(R**2-V**2))
    assert sp.factor(P+Q-(R**2+1)*T)==0
    assert sp.factor(B**2-4*A*G-4*L**2*(R+1)**4*T**2*P*Q)==0
    for lead,const,expected in [
        (H+1,(H-1)*(R**2+1-2*R*sn),base_factor*(V**2*P*den**2-n**2*Q)/V**2),
        (H-1,(H+1)*L,-base_factor*L**2*(V**2*P-Q)),
    ]:
        assert sp.factor(A*const**2-B*const*lead+G*lead**2-expected)==0


def signed_field(rr,vv,h):
    _,_,P,Q,*_ = data(rr,vv,h)
    return NativeQuadraticFunctionField(field,P/Q)


def signed_root(rr,vv,h,Y):
    a,b,_,Q,T,L,*_ = data(rr,vv,h)
    _,cs = circle(h)
    return L*(1-Y)*(Q*Y-rr*T)/((1+Y)*cs*(rr+vv)*(b-a))


def growth():
    rr,vv,h = map(field,(R,V,H))
    F = signed_field(rr,vv,h)
    rr,vv,h = map(F,(rr,vv,h))
    a,b,P,Q,T,L,A,B,G = data(rr,vv,h)
    Y = F.generator
    root = signed_root(rr,vv,h,Y)
    assert not (A*root**2+B*root+G)
    cols = native_table(coefficients(rr,vv,h,root,F),F)
    z,zp = [F.zero,F.zero,vv*Y,F.one],[F.zero,F.zero,-vv*Y,F.one]
    check_growth(F,cols,z,zp)


def signed_vectors(rr,vv,h,F):
    sn,cs = circle(h)
    Y = F.generator
    _,_,_,Q,*_ = data(rr,vv,h)
    ell = (rr**2+1)*vv-2*rr**2*sn
    J = h*(h**2+1)*(rr**2+1)-4*h*rr**2+vv*((h**2+1)*(rr**2+1)-4*h**2)
    A0 = (rr-1)*(1+h**2)**2*Q/(4*h*(h**2-1)*(rr**2-vv**2))
    w2 = [A0*(h**2+1)*ell*(1-h*Y)/(vv*J),-A0*(1+h*Y)/(h-vv),F.one,F.zero]
    w1 = [(rr-1)*(h*vv-1)*ell/(2*sn*cs*(rr**2-vv**2)),F.zero,-h*vv,F.one]
    x,y,P0,Q0 = ([F(a) for a in row] for row in sp.eye(4).tolist())
    z,zp = [F.zero,F.zero,vv*Y,F.one],[F.zero,F.zero,-vv*Y,F.one]
    return x,y,P0,Q0,z,zp,w1,w2


def geometry(rr,vv,h,coord):
    F = signed_field(rr,vv,h)
    rr,vv,h,coord = map(F,(rr,vv,h,coord))
    cols = native_table(coefficients(rr,vv,h,coord,F),F)
    return F,cols,signed_vectors(rr,vv,h,F)


def laurent_parts(rr,vv,h):
    tables = [native_table(coefficients(rr,vv,h,field(n)),field) for n in (1,-1,2)]
    plus,middle,minus = [],[],[]
    for triple in zip(*tables):
        rows = [[],[],[]]
        for a,b,c in zip(*triple):
            mid = (a+b)/2
            lead = (2*(c-mid)-(a-b)/2)/3
            for row,w in zip(rows,(lead,mid,(a-b)/2-lead)):
                row.append(w)
        for table,row in zip((plus,middle,minus),rows):
            table.append(row)
    return plus,middle,minus


def check_span(rows,extra,F):
    # The first three rows have a nonzero three-column minor. Its cofactor vectors
    # test membership without introducing quadratic-extension denominators.
    pivot = (0,2,4)
    @lru_cache(None)
    def minor(rr,cc):
        if len(rr)==1:
            return rows[rr[0]][cc[0]]
        return sum(((-1)**j*rows[rr[0]][col]*minor(rr[1:],cc[:j]+cc[j+1:])
                    for j,col in enumerate(cc)),F.zero)
    assert minor((0,1,2),pivot)
    for col in (1,3,5):
        indices = pivot+(col,)
        cofactors = [(-1)**(3+j)*minor((0,1,2),indices[:j]+indices[j+1:]) for j in range(4)]
        for row in extra:
            assert not sum((v*row[j] for v,j in zip(cofactors,indices)),F.zero)


def check_geometry():
    rr,vv,h,coord = map(field,(R,V,H,U))
    lead,mid,tail = laurent_parts(rr,vv,h)
    native = native_table(coefficients(rr,vv,h,coord),field)
    assert rank(lead,field)==rank(tail,field)==1
    for a,b,c,row in zip(lead,mid,tail,native):
        assert all(x*coord+y+z/coord==w for x,y,z,w in zip(a,b,c,row))
    # Any minor of a U-independent left multiple of this table is Laurent
    # of orders at most one in each direction, even for a five-row minor.
    for value in (1,-1,2):
        F,cols,(x,y,P,Q,z,zp,w1,w2) = geometry(rr,vv,h,field(value))
        for first,last in ((z,zp),(zp,z)):
            for left in (True,False):
                assert all(not dot(last,col) for col in zip(*product_rows(cols,first,left)))
        added = []
        for extra,plane in [(P,(z,w2)),(w2,(x,y))]:
            rows = product_rows(cols,extra)
            added.extend([[dot(pt,col) for col in zip(*rows)] for pt in plane])
        check_span(product_rows(cols,z),added,F)
    # A point with both squares nonzero, outside the two equal-square charts.
    F,cols,(x,y,P,Q,z,zp,w1,w2) = geometry(*map(field,(2,4,3,1)))
    assert F.square==field(113)/1412
    for pt,left in product((x,y,z,zp),(True,False)):
        assert rank(product_rows(cols,pt,left),F)==3
    for first,last in [(x,y),(P,Q),(y,w1),(z,w2)]:
        assert rank(product_rows(cols,first)+product_rows(cols,last),F)==5


if __name__=="__main__":
    identities()
    growth()
    check_geometry()
    print("PASS: primitive quadratic growth divisor, all collisions, generic plane inclusions and a regular open")
