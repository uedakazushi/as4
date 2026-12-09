#!/usr/bin/env python3
"""Two commuting intrinsic parents cannot give an original nonzero principal Pfaffian."""
import gzip
import hashlib
import json
import resource
import signal
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_strategy271_ell_ray_finite import exact, fraction, primitive, strip
from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms, reciprocal
from verify_first_I_strategy279_reciprocal_nil_parents import ROOT, SOURCE, SOURCE_SHA


S=fmpq_mpoly_ctx.get(('n','s','r','H','L','l','d'))
n,s,r,H,L,l,d=S.gens()
I,O=S.constant(1),S.constant(0)
BASE=[s,s-1,s+1,r]
OPEN=BASE+[H,H-1,s-H,s*H-1]
V=fmpq_mpoly_ctx.get(('n','u','A','C','a','c','d'))
N,U,A,C,a,c,delta=V.gens()
E=n*r-r*r-r-1
E2=n*s*s*r-s**4-s*s*r-r*r
J=n*s*s*r-n*r*r+(s*s-1)*r*L-s*s+r**3


def unrestricted_to_zero(p):
    return V.from_dict({(n,u,A,C,a,c,0):w for (n,u,A,C,k,a,c,j),w in p.to_dict().items() if not k and not j})


def dimensionless(p):
    if not p:
        return O
    vals={}
    for (n,u,A,C,a,c,d),w in p.to_dict().items():
        m=(n,int(u-A-C-a-c),A+a,a,C,c,d)
        vals[m]=vals.get(m,0)+w
    a0=min(m[1] for m,w in vals.items() if w)
    assert all((m[1]-a0)%2==0 for m,w in vals.items() if w)
    return S.from_dict({(n,(u-a0)//2,r,H,L,l,d):w for (n,u,r,H,L,l,d),w in vals.items() if w})


def clean(p,gates=BASE):
    return primitive(strip(p,gates)) if p else p


def same(p,q,gates=BASE):
    a,b=clean(p,gates),clean(q,gates)
    assert a==b or a==-b


def substitute(q,axis,num,den=I):
    if not q:
        return q
    dg=int(q.degrees()[axis])
    return sum((v*prod(g**m[i] for i,g in enumerate(S.gens()) if i!=axis)
                *num**m[axis]*den**(dg-m[axis]) for m,v in q.to_dict().items()),O)


def matching_pivots():
    payload=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(payload).hexdigest()==SOURCE_SHA
    src=json.loads(gzip.decompress(payload))
    matrix=src['fresh_global_physical_AS_unit_phase_b_and_two_way_source_maps']['actual_original_raw_twelve_phase_map_in_x0_x1_x2_b']
    _,u,A,_,k,a,_,_=Q.gens()
    G=(k*k-1)*A*A*(u*u-1)**3
    den=-2*G
    p0={}
    p1={}
    for i in (6,7):
        r=list(map(lambda q:fmpq_mpoly(q,Q),matrix[i]))
        p0[i]=exact(r[0]*u*u*(u+A)-r[1]*u*(1-u**4)+2*u*(1-u**4)*r[3],u*(u**4-1))
        p1[i]=exact(r[0]*u*(1+u*a)+r[1]*(1-u**4)*a,u*(u**4-1))
    dg=max(int(p.degrees()[1]) for p in [den]+list(p0.values())+list(p1.values()))
    second=reciprocal(den,dg)
    W={i:p0[i]*second-reciprocal(p1[i],dg)*den for i in (6,7)}
    T={i:p1[i]*second-reciprocal(p0[i],dg)*den for i in (6,7)}
    return W,T,den*second,src


def sources():
    rows=[dimensionless(unrestricted_to_zero(p)+delta*unrestricted_to_zero(q)) for p,q in projected_forms()]
    W,T,den,src=matching_pivots()
    p=unrestricted_to_zero(W[6])+delta*unrestricted_to_zero(T[6])
    q=unrestricted_to_zero(W[7])+delta*unrestricted_to_zero(T[7])
    xn,xd=fraction(A*(U*U-1)*(a*q-p),(A-a)*U*(U*U+1)*unrestricted_to_zero(den))
    units=[U,U-1,U+1,U*U+1,A,a,A-a]
    assert strip(xd,units).is_constant()
    x0,x0d=delta*(1+U*a)+U*(U+A),2*(1-U**4)
    x1,x1d=a*delta-U,2*U
    g=[unrestricted_to_zero(fmpq_mpoly(t,Q)) for t in
       src['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']
          ['actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b']]
    pf=dimensionless(primitive(strip(g[0]*x0*x1d*xd+g[1]*x1*x0d*xd+
                                     g[2]*xn*x0d*x1d+g[3]*x0d*x1d*xd,units)))
    return rows,pf


P=n*s*r*(H*r-1)+s*s-H*r**3
R=n*H*r*(r-s)+s-H**2*r**3
R1=r*s*(H-1)*L+r*(s-1)*l+P
R2=-r*(s-1)*H*L+r*(1-H)*l+R


def generic(q):
    dd=max(m[4]+m[5] for m in q.to_dict()) if q else 0
    Z=r*(s-H)*(s*H-1)
    p=(H-1)*P+(s-1)*R
    t=-(s-1)*H*P-s*(H-1)*R
    return sum((w*n**i*s**b*r**j*H**h*p**e*t**f*Z**(dd-e-f)*d**k
                for (i,b,j,h,e,f,k),w in q.to_dict().items()),O)


def boundary(q,idx):
    hn,hd=(s,I) if idx<2 else (I,s)
    f=substitute(q,3,hn,hd)
    den=r*(s-1)*hd
    f=substitute(f,5,-substitute(P,3,hn,hd)+den*(-s*L if idx<2 else L),den)
    if idx==0:
        f=substitute(f,2,I)
    elif idx==1:
        f=substitute(f,0,r*r+r+1,r)
    return clean(f)


def coefficient(q,axis,degree):
    return S.from_dict({m[:axis]+(0,)+m[axis+1:]:w for m,w in q.to_dict().items() if m[axis]==degree})


def remainder_in_L(f,g):
    lc=coefficient(g,4,2)
    assert strip(lc,BASE).is_constant()
    while f and f.degrees()[4]>=2:
        dg=int(f.degrees()[4])
        f=clean(lc*f-coefficient(f,4,dg)*L**(dg-2)*g)
    return f


def common_zero_or_rank_zero(qs,T):
    assert all(not q%T for q in qs)


def check():
    rows,pf=sources()
    assert not generic(R1) and not generic(R2)
    T=(r-1)*(s-r*H)*E*(n*s*r*H-s*s-s*r*H-r*r*H*H)
    b=s*s+s*d-r**3*(H**3*d+H**2*d+H**2+H*d+H+1)
    vals=[clean(generic(p),OPEN) for p in rows]
    common_zero_or_rank_zero(vals,T)
    same(vals[1],T*(H*d+1),OPEN)
    same(vals[4],T*b,OPEN)
    assert substitute(b,6,-I,H)==s*(s*H-1)
    same(substitute(R1+R2,3,s), (r-1)*E)
    assert not substitute(s*R2-R1,3,I,s)
    for idx,T,b in [(0,(L+2)*(n+L-1),s*s*d+1),
                    (1,(r+L+1)*(r**3+r*L+1),
                     s**3*r**3*d+s*s*r**3*d+s*s*r**3-s*s+s*r**3*d+s*r**3-s*d+r**3)]:
        qs=[boundary(f,idx) for f in rows]
        common_zero_or_rank_zero(qs,T)
        same(qs[1],T*(s*d+1))
        same(qs[4],T*b)
        assert strip(substitute(b,6,-I,s),BASE).is_constant() and substitute(b,6,-I,s)
    qs=[boundary(f,2) for f in rows]
    pf=boundary(pf,2)
    same(qs[0],(s-d)*J)
    jl,jd=s*s-r**3-n*r*(s*s-r),r*(s*s-1)
    assert not substitute(J,4,jl,jd)
    js=[clean(substitute(q,4,jl,jd)) for q in qs]
    T=(r-1)*(s*s-r)*E*E2
    common_zero_or_rank_zero(js,T)
    same(js[1],T*(s+d))
    assert not substitute(substitute(pf,4,jl,jd),6,-s)
    f,g,p=[clean(substitute(q,6,s)) for q in (qs[1],qs[4],pf)]
    D=(s-r)*(n*s*r-s*s-s*r-r*r)
    same(remainder_in_L(g,f),D*J)
    assert not remainder_in_L(p,f)%D
    for q in rows+[pf,f,g,p]:
        assert len(q)<100000 and q.total_degree()<=100 and max(t.height_bits()for t in q.coeffs())<=40000


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    check()
    print('PASS both intrinsic ratios zero: all double-parent branches incompatible with a nonzero original principal Pfaffian.')
