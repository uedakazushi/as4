#!/usr/bin/env python3
"""Exclude a=A/u^2 for a commuting first nil parent using both physical parents and Pf."""
import resource
import signal
from math import prod

from flint import fmpq_mpoly
from verify_first_I_strategy271_ell_ray_finite import exact, fraction, primitive, strip
from verify_first_I_strategy279_both_ratios_zero_empty import matching_pivots
from verify_first_I_strategy279_joint_nil_phase import Q
from verify_first_I_strategy283_one_zero_secondary_ratio import S,n,s,r,H,L,l,j,d,one,zero,sub,coeff,equations
from verify_first_I_strategy283_one_zero_secondary_a_u_empty import V,U,A,a,D,dimensionless


GATES=[s,r,s-1,s+1,j,j-1,j+1,s*s-r]
K=s**5-2*s**4+s**3*r+s*s*r*r-2*s*r**3+r**3
LD=s*s*r
LN=-s**4-r**3
NN=s**4+s*s*r+r*r
E=n*LD-NN


def clean(p):
    return primitive(strip(p,GATES)) if p else p


def same(p,q):
    a,b=clean(p),clean(q)
    assert a==b or a==-b


def chart(q):
    return clean(sub(sub(q,3,one,s),4,LN,LD))


def pfaffian():
    W,T,den,src=matching_pivots()
    def fixed(p):
        return V.from_dict({(n,u,A,C,a,c,j,0):w for (n,u,A,C,k,a,c,j),w in p.to_dict().items() if not k})
    v6=fixed(W[6])+D*fixed(T[6])
    v7=fixed(W[7])+D*fixed(T[7])
    xn,xd=fraction(A*(U*U-1)*(a*v7-v6),(A-a)*U*(U*U+1)*fixed(den))
    assert strip(xd,[U,U-1,U+1,U*U+1,A,a,A-a,V.gens()[6]-1,V.gens()[6]+1]).is_constant()
    g=[fixed(fmpq_mpoly(q,Q)) for q in src['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']
       ['actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b']]
    x0,b0=D*(1+U*a)+U*(U+A),2*(1-U**4)
    x1,b1=a*D-U,2*U
    p=g[0]*x0*b1*xd+g[1]*x1*b0*xd+g[2]*xn*b0*b1+g[3]*b0*b1*xd
    p=dimensionless(p)[0]
    P=n*s*r*(H*r-1)+s*s-H*r**3
    for i,num,den in [(5,-P-r*s*(H-1)*L,r*(s-1)),(7,(s-1)*(j-1),H-1),
                      (3,one,s),(4,LN,LD)]:
        p=clean(sub(p,i,num,den))
    return p


def check():
    rows=equations()
    wr=[clean(sub(q,7,(s-1)*(j-1),H-1)) for q in rows]
    same(sub(wr[6],3,one,s),LD*L-LN)
    # At E=0 both coefficients of all six rows already vanish for unrestricted d.
    assert all(not sub(chart(q),0,NN,LD) for q in rows[:6])
    fs=[chart(q) for q in wr]
    assert all(not q%E for q in fs)
    f,g=[clean(exact(fs[i],E)) for i in (1,4)]
    assert f.degrees()[0]==g.degrees()[0]==1
    a,b=coeff(f,0,1),coeff(f,0,0)
    same(a*coeff(g,0,0)-b*coeff(g,0,1),(s-r)*K)
    pf=pfaffian()
    assert not sub(pf,0,-b,a)%((s-r)*K)
    jn,jd=s*s-2*s*r+r,s*s-r
    same(a,j*jd-jn)
    pf=clean(sub(pf,6,jn,jd))
    assert not pf%(s-r)
    g=clean(sub(g,6,jn,jd))
    assert not g%(s-r)
    g=exact(g,s-r)
    a,b=coeff(g,0,1),coeff(g,0,0)
    assert a and strip(a,GATES).is_constant()
    assert not sub(pf,0,-b,a)%K
    for q in [f,g,pf,K]:
        assert q.total_degree()<=100 and len(q)<100000 and max(v.height_bits() for v in q.coeffs())<=40000


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    check()
    print('PASS commuting first nil with a=A/u²: all complementary second-parent slopes and the original Pf are incompatible.')
