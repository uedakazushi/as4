#!/usr/bin/env python3
"""Global affine formula for the other intrinsic ratio when the first one is zero."""
import resource
import signal
from math import prod

from flint import fmpq_mpoly_ctx
from verify_first_I_strategy271_ell_ray_finite import exact, primitive, strip
from verify_first_I_strategy279_joint_nil_phase import projected_forms


S=fmpq_mpoly_ctx.get(('n','s','r','H','L','l','j','d'))
n,s,r,H,L,l,j,d=S.gens()
zero,one=S.constant(0),S.constant(1)
GATES=[s,r,H,d,j,j-1,j+1,s-1,s+1,H-1]


def norm(p):
    return primitive(strip(p,GATES)) if p else p


def matching_row(pair):
    # k=0, with r=uA, H=a/A, L=uC and l=uc. Only one common Laurent u power is removed.
    terms={}
    for idx,p in enumerate(pair):
        for (n,u,A,C,k,a,c,j),q in p.to_dict().items():
            if k:
                continue
            m=(n,u-A-C-a-c,A+a,a,C,c,j,idx)
            terms[m]=terms.get(m,0)+q
    lo=min(m[1] for m,w in terms.items() if w)
    assert all((m[1]-lo)%2==0 for m,w in terms.items() if w)
    return S.from_dict({(n,(u-lo)//2,r,H,L,l,j,d):w for (n,u,r,H,L,l,j,d),w in terms.items() if w})


def sub(p,i,a,b=one):
    if not p:
        return p
    deg=int(p.degrees()[i])
    return sum((w*prod(x**m[k] for k,x in enumerate(S.gens()) if k!=i)
                *a**m[i]*b**(deg-m[i]) for m,w in p.to_dict().items()),zero)


def coeff(p,ix,degree):
    return S.from_dict({m[:ix]+(0,)+m[ix+1:]:q for m,q in p.to_dict().items() if m[ix]==degree})


def same(p,q):
    a,b=norm(p),norm(q)
    assert a==b or a==-b


def basepoint(p):
    if not p:
        return p
    den=s*r*H
    N=s*s+s*r*H+r*r*H*H
    K=-s*s-r**3*H*H
    assert all(m[5]==0 for m in p.to_dict())
    degree=max(m[0]+m[4] for m in p.to_dict())
    return sum((w*N**i*s**b*r**t*H**h*K**e*l**f*j**jj*d**v*den**(degree-i-e)
                for (i,b,t,h,e,f,jj,v),w in p.to_dict().items()),zero)


def equations():
    P=n*s*r*(H*r-1)+s*s-H*r**3
    R=n*H*r*(r-s)+s-H**2*r**3
    R2=-r*(s-1)*H*L+r*(1-H)*l+R
    E2=n*s*H*r*(1-H*r)+(1-s)*H*r*l+H**3*r**3-s*s
    fs=[matching_row(row) for row in projected_forms()]
    fs.append(s*(j*j-1)*R2+2*d*j*E2)
    return [norm(sub(q,5,-P-r*s*(H-1)*L,r*(s-1))) for q in fs]


def check():
    fs=equations()
    for p in fs:
        assert not basepoint(p)
    a,b=fs[0],fs[2]
    assert all(m[0]+m[4]<=1 for p in (a,b,fs[6]) for m in p.to_dict())
    W=(s-1)*(j-1)-(H-1)*d
    same(coeff(a,0,1)*coeff(b,4,1)-coeff(a,4,1)*coeff(b,0,1),(s-r*H)*W)
    # If W is nonzero and s=rH the following three rows are needed.
    hrows=[norm(sub(q,3,s,r)) for q in fs]
    Z=r+L+1
    assert all(not q%Z for q in hrows)
    rs=[exact(hrows[i],Z) for i in (0,2,6)]
    assert all(p.degrees()[7]<=1 for p in rs)
    same(sub(rs[0],2,one),one)
    K=s**2*r*j-s**2*r+s**2*j+s**2-4*s*r*j+r*r*j+r*r+r*j-r
    same(coeff(rs[0],7,1)*coeff(rs[2],7,0)-coeff(rs[0],7,0)*coeff(rs[2],7,1),(r-1)*K)
    same(coeff(rs[2],7,1),s-r)
    same(sub(rs[2],7,(s-1)*(j-1)*r,s-r),(s-r)*K)
    B=fmpq_mpoly_ctx.get(('u','A','x0','x1','b','j'))
    U,A,x0,x1,b,j0=B.gens()
    s0=U**2
    db=2*((1-s0*s0)*x0-s0*x1-(s0+U*A/2)*b)
    a_times_db=U*(2*x1+b)
    # A*b times [(s-1)*(j-1)-d*(H-1)] after evaluating the two nil parents.
    delta_expression=A*(s0-1)*(j0-1)*b-a_times_db+A*db
    affine=A*(s0-1)*j0*b-2*A*(s0*s0-1)*x0-2*(A*s0+U)*x1-((3*s0-1)*A+U*A*A+U)*b
    assert delta_expression==affine
    for f in fs+rs:
        assert len(f)<100000 and f.total_degree()<=100 and max(v.height_bits() for v in f.coeffs())<=40000


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    check()
    print('PASS full unrestricted k=0 secondary intrinsic ratio: every original candidate has delta(H-1)=(s-1)(j-1).')
