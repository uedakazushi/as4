#!/usr/bin/env python3
"""Keep the invariant phase v finite and distinct from 0,-1 at infinity."""
import hashlib
import math
import resource
import signal
from functools import lru_cache

from flint import fmpq, fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as SOURCE

PIN='a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'


def check():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    assert hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()==PIN
    packet=archive(SOURCE)['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    rows=packet['actual_h_one_all15_original_quadratics']
    A=fmpq_mpoly_ctx.get(('s','r','q','v','m','k'))
    s,r,q,v,m,k=A.gens()
    zero,one=A.constant(0),A.constant(1)
    S=s+1
    field=k*k+2*k-1
    slope=(r-1)*S-(s-r)*q
    units=[s,r,q,s-1,s+1,r-1,slope]
    n_num=r*r+r+1+r*m
    ell_num=m*slope
    ell_den=q*(s-1)
    b_num=S*(v+1)
    x_num=r*(2*S*v+q*(v-1))-b_num*v
    x_den=2*v

    def normalize(numerator,denominator):
        g=numerator.gcd(denominator)
        return numerator//g,denominator//g

    def add(x,y):
        return normalize((x[0]*y[1]+y[0]*x[1])%field,x[1]*y[1])

    def multiply(x,y):
        return normalize((x[0]*y[0])%field,x[1]*y[1])

    @lru_cache(None)
    def mon(i,j,h,l,e,d,z):
        return n_num**i*s**j*r**(h+d-i)*ell_num**l*ell_den**(z-l)*k**e

    def pullback(terms):
        d=max((m[0] for m,_ in terms),default=0)
        z=max((m[3] for m,_ in terms),default=0)
        num=sum((mon(*m,d,z)*fmpq(c) for m,c in terms),zero)
        return normalize(num,r**d*ell_den**z)

    def evaluate(row):
        values=[(zero,one),(zero,one)]
        for (i,j,h),entry in row:
            assert j in (0,1) and not entry['imag']
            n1,d1=pullback(entry['real'])
            n2,d2=pullback(entry['den'])
            coeff=normalize(n1*d2,d1*n2)
            phase=x_num**i*b_num**h,x_den**i
            values[j]=add(values[j],multiply(coeff,phase))
        return values

    def strip(g,permitted):
        for u in permitted:
            while g and not g%u:
                g=g//u
        if not g:
            return g
        mult=math.lcm(*(int(z.denominator) for z in g.coeffs()))
        g=g*mult
        return g/math.gcd(*(int(z) for z in g.coeffs()))

    def coefficient(g,j,d):
        return A.from_dict({m[:j]+(0,)+m[j+1:]:z for m,z in g.to_dict().items() if m[j]==d})

    a,b=evaluate(rows[0])
    assert b==(one,one)
    Y=-a[0],a[1]
    inf=[]
    for i in (1,4,10,12):
        c,d=evaluate(rows[i])
        full,denom=add(c,multiply(d,Y))
        assert strip(denom,units+[v,v+1,m]).is_constant()
        f=strip(full,units+[v,v+1,m])
        assert len(f)<6000 and all(2*b+a+l<=100 for b,a,z,v0,l,k0 in f.to_dict())
        deg=f.degrees()
        assert deg[3]==6 and deg[4]==(3 if i==12 else 2)
        head=coefficient(f,4,deg[4])
        if i==12:
            assert strip(head.subs({'v':0}),units)==5*k-2
            assert strip(head.subs({'v':-1}),units)==(2*k-1)*(q+S)*(q*s+S)
        else:
            inf.append(strip(coefficient(head,3,6),units))
    assert inf[0]==((1-4*k)*(s*q+k*S*S))%field
    lines=[]
    for g in inf[1:]:
        # The preceding equation gives q=-k*(s+1)^2/s.
        d=int(g.degrees()[2])
        sub=sum((z*s**(a+d-c)*r**b*(-k*S*S)**c*k**e
                 for (a,b,c,u,m0,e),z in g.to_dict().items()),zero)%field
        lines.append(strip(sub,[s,s-1,s+1,r,r-1]))
    assert lines==[-31*s*k+13*s-13*k+5,13*s*k-5*s+31*k-13]
    det=(coefficient(lines[0],0,1)*coefficient(lines[1],0,0)
         -coefficient(lines[1],0,1)*coefficient(lines[0],0,0))%field
    assert det and det.degrees()[:5]==(0,0,0,0,0)
    print('PASS v=0,-1,infinity excluded; incompatible linear rows determinant',det)
    signal.alarm(0)


if __name__=='__main__':
    check()
