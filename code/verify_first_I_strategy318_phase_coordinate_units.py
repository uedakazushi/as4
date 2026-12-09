#!/usr/bin/env python3
"""Exclude sd=1 and its true reflection Hd=1 on the ordinary transverse chart."""
import resource
import signal
from functools import reduce
from first_I_ex313_additive_parent_table import (
    S,SO,SZ,s,H,k,d,SUNITS,det3,line_data,old,primitive,table,
)

gates=SUNITS+(s-H,k*k-2*k-1)

def confirm_swap():
    # In the four native deviation numerators, u^4 d^3 times the swapped
    # tangent equals the original tangent, with the two parent entries exchanged.
    tangent=line_data()[1]
    for i,j in ((0,0),(1,1),(2,3),(3,2)):
        bags={}
        for m,co in tangent[i].to_dict().items():
            xx,yy,ue,ae,cc,kk,he,lc,jj,de=m
            assert not (xx or yy or cc or lc or jj)
            bags.setdefault((4-ue,he,ae,3-de),{})[kk]=co
        low_u=min([0]+[ix[0] for ix in bags]);low_d=min([0]+[ix[3] for ix in bags])
        f=old.Z
        for (ue,ae,he,de),cs in bags.items():
            f+=old.u**(ue-low_u)*old.A**ae*old.a**he*old.d**(de-low_d)*sum(
                (v*(2-old.k)**i for i,v in cs.items()),old.Z)
        assert f==old.u**(-low_u)*old.d**(-low_d)*tangent[j]

def restricted(row,swap=False):
    bags=[]
    # At sd=1, the swapped phase and scale gain H²/s³ and H³/s³.
    for p,(aa,bb) in zip(row,((-3,2),(-3,3),(0,0)) if swap else ((0,0),)*3):
        b={}
        for (ss,hh,kk,dd),v in p.to_dict().items():
            mon=(aa-ss+dd,bb-hh,kk,0) if swap else (ss-dd,hh,kk,0)
            b[mon]=b.get(mon,0)+v
        bags.append(b)
    low_s=min(m[0] for bag in bags for m in bag);low_H=min(m[1] for bag in bags for m in bag)
    row=[]
    for bag in bags:
        f=S.from_dict({(a-low_s,b-low_H,c,e):v for (a,b,c,e),v in bag.items()})
        row.append(f.compose(s,H,2-k,d) if swap else f)
    g=reduce(lambda a,b:a.gcd(b),row)
    unit=g/primitive(g,gates)
    return [f/unit for f in row]

def proj(f,g,axis):
    q=f.resultant(g,axis)
    assert q and max(q.degrees())<=100
    return primitive(q,gates)

def contradiction(base,projections):
    support=SZ
    for g in projections:
        roots=SO
        for p,e in g.factor()[1]:
            q=proj(base,p,1)
            roots*=q/roots.gcd(q)
        support=support.gcd(roots)
    assert support==SO

def verify():
    confirm_swap()
    raw=table()
    rows=[restricted(q) for q in raw]+[restricted(raw[3],True)]
    ix=((2,3,7),(2,3,8),(0,2,3),(0,1,3),(0,1,4),(2,3,5))
    f=[primitive(det3([rows[i] for i in idx]),gates) for idx in ix]
    a,b,c,e,g,t=f
    assert a.degrees()[0]==b.degrees()[0]==1
    factors=sorted((p for p,n in proj(a,b,0).factor()[1]),key=lambda p:p.degrees()[1])
    assert [x.degrees() for x in factors]==[(0,1,4,0),(0,2,11,0)]
    ae=proj(a,e,0)
    contradiction(factors[0],[ae,proj(a,g,0)])
    contradiction(factors[1],[proj(a,c,0),ae,proj(a,t,0),proj(b,c,0)])

if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. Both sd-1 and Hd-1 are units at all transverse ordinary first-form AS candidates.')
