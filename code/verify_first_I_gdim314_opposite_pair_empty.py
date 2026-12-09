#!/usr/bin/env python3
"""First-form +i and −i cannot occur on the two distinct marked nil directions."""
import resource
import signal
from math import prod

from flint import fmpq_mpoly_ctx

import first_I_gdim310_mixed_incidence as src
from verify_first_I_gdim311_mixed_zero_ratio import original_quadric,phases_on_chart,proportional


def clear_denominators(f,images,zero):
    degree=f.degrees()
    return sum((q*prod(n**i*d**(k-i) for i,k,(n,d) in zip(m,degree,images))
                for m,q in f.to_dict().items()),zero)


def same_root():
    h,p,u,A,C,j=src.B.gens();one=src.O
    images=[(h,one),(p,one),(u,one),(h,u),(-h**3-u*u,h*u),(-one,one)]
    S,lift,phase,rows,beta=phases_on_chart(images,src.BASE)
    assert set(rows)=={1} and len(S.gens())==10
    params=[(1-h*h*p,h),(h-p,one),(u*u+1,u)]
    native=[rows[1]]+[original_quadric(i,phase,lift,params) for i in [1,2,3]]
    a,b,c,d=S.gens()[-4:]
    proportional(beta,lift(h)*d+2*lift(u*u-1)*a,list(map(lift,src.BASE)))
    ring=fmpq_mpoly_ctx.get(('X','M','s','T','b','c'))
    X,M,s,T,b,c=ring.gens();one=ring.constant(1);zero=ring.constant(0)
    # d=1. Physical phases before replacing T are (h*a,h*u*b,c,1).
    def reduce_phase(f):
        terms=[]
        for m,q in f.to_dict().items():
            h_degree,p_degree,u_degree=m[:3]
            assert not any(m[3:6])
            a_degree,b_degree,c_degree,_=m[-4:]
            terms.append((h_degree-2*p_degree+a_degree+b_degree,p_degree,
                          u_degree+b_degree,a_degree,b_degree,c_degree,q))
        low_h=min(m[0] for m in terms); low_u=min(m[2] for m in terms)
        assert all((r[0]-low_h)%3==0 and (r[2]-low_u)%2==0 for r in terms)
        reduced={((ha-low_h)//3,pa,(ua-low_u)//2,aa,ba,ca):q
                 for ha,pa,ua,aa,ba,ca,q in terms}
        assert len(reduced)==len(terms)
        g=ring.from_dict(reduced)
        return clear_denominators(g,[(X,one),(M-X-s*s,s),(s,one),
                 (T-1,2*(s-1)),(b,one),(s*b-c,one)],zero)
    forms=list(map(reduce_phase,native))
    assert all(f.degrees()[4]==0 and f.degrees()[5]==1 for f in forms)
    def lc(f):
        return ring.from_dict({m[:-1]+(0,):q for m,q in f.to_dict().items() if m[-1]})
    common=X*(s+1)*(T-1)-s*(s+1)*(s*T-1)
    obstructions=[common+M*(s*T-1),common+M*(s*T-T),common+M*(1-T)]
    for f,target in zip(forms[1:],obstructions):
        actual=forms[0]*lc(f)-f*lc(forms[0])
        proportional(actual,target,(X,s,T,M,s-1))
    assert obstructions[0]-obstructions[1]==M*(T-1)
    assert obstructions[1]-obstructions[2]==M*(s*T-1)


def distinct_roots():
    h,g,u,A,C,j=src.B.gens();one=src.O
    pp=(-h*g*g-1,h*g)
    images=[(h,one),pp,(u,one),(g,u),(-g**3-u*u,g*u),(-one,one)]
    units=src.BASE+(g,h-g)
    S,lift,phase,rows,beta=phases_on_chart(images,units)
    d=S.gens()[-1]
    params=[(h*h*g*g+h+g,h*g),(h*h*g+h*g*g+1,h*g),(u*u+1,u)]
    f=original_quadric(10,phase,lift,params)
    proportional(f,d*beta*lift(h*g**2-u*u),list(map(lift,units)))


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    distinct_roots();same_root()
    signal.alarm(0)
    print('PASS opposing exceptional ratios on two nils: distinct roots force collision with the forbidden sheet; equal roots force u²=1 by three native eliminants')


if __name__=='__main__':
    verify()
