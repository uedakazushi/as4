#!/usr/bin/env python3
"""Exclude the H branch of the all-coefficient D=0 ordinary boundary."""
import itertools
import resource
import signal
from functools import reduce

from flint import fmpq_mpoly_ctx
import verify_first_I_strategy308_boundary_phase_trichotomy as phase

R=fmpq_mpoly_ctx.get(('s','k','C','x','y','p','P'))
s,k,C,x,y,p,P=R.gens()
zero,one=R.constant(0),R.constant(1)
strip,group=phase.strip,phase.group
indexes=(1,2,11,3,6,8,9,10)


def substitute(f,idx,num,den):
    return sum((c*num**e*den**(f.degrees()[idx]-e) for (e,),c in group(f,(idx,)).items()),f.context().constant(0))


def descend(f):
    parity={(m[2]+m[7])%2 for m in f.monoms()}
    assert len(parity)==1
    h=parity.pop()
    return R.from_dict({((u+q-h)//2,k,C,x,y,p,q):v for (x,y,u,k,C,p,t,q),v in f.to_dict().items() if t==0})


def array(poly):
    a,b=poly.derivative(4),poly.derivative(5)
    row=(a,b,poly-a*y-b*p)
    assert all(all(f.degrees()[i]<=0 for i in (3,4,5,6)) for f in row)
    return row


def cross(v,w):
    a,b,c=v
    d,e,f=w
    return (b*f-c*e,c*d-a*f,a*e-b*d)


def gcd(seq):
    return reduce(lambda a,b:a.gcd(b),seq,zero)


def verify():
    base=phase.original_q()
    u,h=phase.u,phase.k
    num=-u*(h*h+2*h-1)
    den=2*(u*u-1)*(h*h-1)
    rows={}
    for i in indexes:
        value=strip(substitute(base[i],6,num,den),phase.units)
        assert value.degrees()[6]==0
        rows[i]=descend(value)
    mats=[array(rows[i]) for i in (1,2,11)]
    product=cross(*mats[:2])
    units=[k,k-1,k+1,C,s,s-1]
    linear=strip(sum((a*b for a,b in zip(product,mats[2])),zero),units)
    m=linear.derivative(0)
    c=linear-m*s
    assert m==k*(k*k+1)*(k**4+2*k**3-8*k**2+2*k-1)
    assert c==-(k-1)*(k+1)*(k**6+2*k**5-7*k**4+12*k**3-25*k**2-6*k-1)/2
    assert m.gcd(c)==1
    # s=-c/m and s,s-1 are units.
    units.extend(f for q in (m,c,m+c) for f,e in q.factor()[1])
    rows={i:strip(substitute(f,0,-c,m),units) for i,f in rows.items()}
    mats=[array(rows[i]) for i in (1,2,11)]
    crosses=[cross(a,b) for a,b in itertools.combinations(mats,2)]
    for v in crosses:
        for h in v:
            assert len({m[2] for m in h.monoms()})<=1
    assert strip(gcd(h for v in crosses for h in v),units)==1
    # The augmented matrix has rank two everywhere. Its minors share
    # the following primitive, rational solution vector.
    side=tuple(h/gcd(crosses[0]) for h in crosses[0])
    for v in crosses:
        d=gcd(v)
        w=[h/d for h in v]
        assert all(a*side[2]==side[i]*w[2] for i,a in enumerate(w))
    ny,np,den=side
    assert gcd(side)==1
    assert not den.derivative(2)
    # Since the two coefficient columns have rank two at a solution,
    # some nonzero minor is a polynomial multiple of this den.
    units.extend(f for f,e in den.factor()[1])
    end=[]
    for i in (3,6,8,9,10):
        blocks=group(rows[i],(4,5))
        d=max(a+b for a,b in blocks)
        f=strip(sum((h*ny**a*np**b*den**(d-a-b) for (a,b),h in blocks.items()),zero),units)
        a=f.derivative(3)
        f0=(f-x*a)/(C*C)
        assert all(all(v.degrees()[i]<=0 for i in (0,2,3,4,5,6)) for v in (a,f0))
        end.append((a,f0))
    assert strip(gcd(a*d-c*b for (a,b),(c,d) in itertools.combinations(end,2)),units)==1


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. The H=0 boundary has no first-form AS for any permitted coefficient.')
