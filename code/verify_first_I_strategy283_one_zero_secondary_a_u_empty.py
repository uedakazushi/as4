#!/usr/bin/env python3
"""Exclude secondary a=u for all original AS with first intrinsic ratio zero."""
import resource
import signal
from functools import reduce
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_strategy271_ell_ray_finite import exact, fraction, primitive, strip
from verify_first_I_strategy279_both_ratios_zero_empty import matching_pivots
from verify_first_I_strategy283_one_zero_secondary_ratio import (
    S,n,s,r,H,L,l,j,d,one,zero,sub,coeff,equations,
)
from verify_first_I_strategy279_joint_nil_phase import Q


JD=s*s*r+s*s-4*s*r+r*r+r
JN=(r-1)*(s*s-r)
P=n*s*r*(H*r-1)+s*s-H*r**3
GATES=[s,r,s-1,s+1,r-1,s-r,s*s-r,JD]
Z=s**4*r+s**4-4*s**3*r+4*s*s*r-4*s*r+r*r+r
G=s*s*r+3*s*s-8*s*r+3*r*r+r
T=s**3*r*r+3*s**3*r-6*s*s*r*r-5*s*s*r-s*s+s*r**3+5*s*r*r+6*s*r-3*r*r-r
FS=s**6-5*s**5+12*s**4-14*s**3+12*s*s-5*s+1

V=fmpq_mpoly_ctx.get(('n','u','A','C','a','c','j','d'))
N,U,A,C,a,c,J,D=V.gens()


def clean(f,gates=GATES):
    return primitive(strip(f,gates)) if f else f


def same(f,g,gs=GATES):
    p,q=clean(f,gs),clean(g,gs)
    assert p==q or p==-q


def au(q):
    # All denominators of the following three substitutions are true units.
    q=sub(q,7,(s-1)*(j-1),H-1)
    q=sub(q,3,s,r)
    return clean(sub(q,6,JN,JD))


def chart_pair(p,q):
    # Homogenize the numerator and denominator to the same degree at each step.
    for i,a,b in [(5,-P-r*s*(H-1)*L,r*(s-1)),(7,(s-1)*(j-1),H-1),(3,s,r),(6,JN,JD)]:
        deg=max(0,int(p.degrees()[i]),int(q.degrees()[i]))
        pp=sub(p,i,a,b)*b**(deg-max(0,int(p.degrees()[i])))
        qq=sub(q,i,a,b)*b**(deg-max(0,int(q.degrees()[i])))
        p,q=fraction(pp,qq)
    return p,q


def dimensionless(p):
    vals={}
    for (n,u,A,C,a,c,j,d),w in p.to_dict().items():
        m=n,u-A-C-a-c,A+a,a,C,c,j,d
        vals[m]=vals.get(m,0)+w
    low=min(m[1] for m,w in vals.items() if w)
    assert all((m[1]-low)%2==0 for m,w in vals.items() if w)
    return S.from_dict({(n,(u-low)//2,r,H,L,l,j,d):w for (n,u,r,H,L,l,j,d),w in vals.items() if w}),low


def original_phases():
    W,TT,den,src=matching_pivots()
    def fixed(p):
        return V.from_dict({(n,u,A,C,a,c,j,0):w for (n,u,A,C,k,a,c,j),w in p.to_dict().items() if not k})
    a6=fixed(W[6])+D*fixed(TT[6])
    a7=fixed(W[7])+D*fixed(TT[7])
    xn,xd=fraction(A*(U*U-1)*(a*a7-a6),(A-a)*U*(U*U+1)*fixed(den))
    x,ix=dimensionless(xn)
    y,iy=dimensionless(xd)
    assert ix-iy==-4
    ph=[chart_pair(d*(1+r*H)+s+r,2*(1-s*s)),chart_pair(r*H*d-s,2*s),
        chart_pair(x,s*s*y),(one,one)]
    common=reduce(lambda a,b:exact(a*b,a.gcd(b)),[b for a,b in ph])
    assert strip(common,GATES).is_constant()
    return [a*exact(common,b) for a,b in ph],src


def source_polys():
    phases,src=original_phases()
    records=src['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
    gamma=src['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']['actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b']
    vals=[[([int(a==i) for a in range(4)],p) for i,p in enumerate(gamma)]]
    vals.extend(records[i]['actual_x0_x1_x2_b_quadric'] for i in (10,0,1))
    base=fmpq_mpoly_ctx.get(('n','u','A','C','k'))
    out=[]
    for rows in vals:
        terms=[]
        for ex,text in rows:
            poly=fmpq_mpoly(text,base)
            data={(n,u-A-C,A,C):v for (n,u,A,C,k),v in poly.to_dict().items() if not k}
            if data:
                terms.append((ex,data))
        m0=min(m[1] for _,b in terms for m in b)
        q=zero
        for ex,data in terms:
            assert all((m[1]-m0)%2==0 for m in data)
            p=S.from_dict({(n,(u-m0)//2,A,0,C,0,0,0):v for (n,u,A,C),v in data.items()})
            q+=p*prod(x**i for x,i in zip(phases,ex))
        out.append(clean(q))
    return out


def cramer():
    fs=[au(q) for q in equations()]
    z=r+L+1
    assert all(not f%z for f in fs)
    a,b=[exact(fs[i],z) for i in (1,4)]
    def linear(q):
        assert all(m[0]+m[4]<=1 for m in q.to_dict())
        return coeff(q,0,1),coeff(q,4,1),coeff(coeff(q,0,0),4,0)
    A,B,C=linear(a)
    D,E,F=linear(b)
    den,nu,lv=A*E-B*D,B*F-C*E,C*D-A*F
    g=den.gcd(nu).gcd(lv)
    assert strip(g,GATES).is_constant()
    den,nu,lv=[exact(p,g) for p in (den,nu,lv)]
    same(den,Z)
    return den,nu,lv,a


def solve_shape(q,de,nu,lv):
    dg=max(m[0]+m[4] for m in q.to_dict())
    assert all(not (m[3] or m[5] or m[6] or m[7]) for m in q.to_dict())
    f=sum((v*nu**a*s**b*r**c*lv**e*de**(dg-a-e) for (a,b,c,_,e,_,_,_),v in q.to_dict().items()),zero)
    assert f.total_degree()<=50
    return clean(f)


def quotient_sub(q,i,x):
    return sum((w*prod(g**m[k] for k,g in enumerate(S.gens()) if k!=i)*(x**m[i]%FS)
                for m,w in q.to_dict().items()),zero)%FS


def check():
    assert sub(JD,2,s*s)==2*s*s*(s-1)**2
    de,nu,lv,row=cramer()
    pf,q10,q0,q1=source_polys()
    proven=[solve_shape(q,de,nu,lv) for q in (pf,q10,q0,q1)]
    assert not proven[0]%T
    same(proven[1],G*T,GATES+[Z])
    rq=[G.resultant(clean(q,GATES+[Z]),2) for q in proven[2:]]
    assert rq[0].gcd(rq[1])==s**10*(s-1)**22
    assert all(q.degrees()[1]<=50 for q in rq)

    # Remaining common zero de=nu=lv=0.
    same(Z.resultant(nu,2),FS)
    rs=(4*s**5-19*s**4+42*s**3-38*s**2+26*s-6)/5
    residual=nu
    while residual and residual.degrees()[2]>=2:
        dg=int(residual.degrees()[2])
        residual-=coeff(residual,2,dg)*r**(dg-2)*Z
    residual%=FS
    assert residual.degrees()[2]==1
    assert coeff(residual,2,1).gcd(FS).is_constant() and not quotient_sub(residual,2,rs)
    ls=(-n*s*s+2*n*s-2*n)+(-6*s**5+31*s**4-73*s**3+87*s*s-69*s+29)/5
    row=quotient_sub(row,2,rs)
    assert coeff(row,4,1).gcd(FS).is_constant() and not quotient_sub(row,4,ls)
    f0,f1=[quotient_sub(quotient_sub(q,2,rs),4,ls) for q in (q10,q0)]
    assert f0.degrees()[0]==1 and f1.degrees()[0]==2
    assert (f0.resultant(f1,0)%FS).gcd(FS).is_constant()


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    check()
    print('PASS one commuting intrinsic parent: secondary a=u is fully AS-empty, including the exceptional sextic.')
