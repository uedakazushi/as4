#!/usr/bin/env python3
"""Exclude the commuting marked parent on D=0 and C nonzero at all coefficients."""
import hashlib
import itertools
import json
import resource
import signal
from functools import cache,reduce
from flint import fmpq_mpoly,fmpq_mpoly_ctx
import verify_first_I_strategy308_boundary_phase_trichotomy as a
import verify_first_I_gdim306_positive_moving_parent as native
from verify_first_I_strategy309_boundary_H_empty import cross,substitute

strip,group=a.strip,a.group
R=fmpq_mpoly_ctx.get(('s','V','T','X','Y','Z','P'))
s,V,T,X,Y,Z,P=R.gens()
B=fmpq_mpoly_ctx.get(('s','V'))
ss,vv=B.gens()
zero=R.constant(0)
indexes=(1,2,3,4,5,6,8,9,10,11,13,14,15)


def phases():
    no,nz=native.ONE,native.ZERO
    eq,beta=native.incidence(native.kernel(),native.frame(),(no,nz,native.C,nz),nz,(2,3))
    rows=dict(enumerate([row+[nz] for row in eq]+[beta+[-no]]))
    gates=(native.u,native.u-1,native.u+1,native.C)
    hist=[]
    for i,j in ((5,0),(0,4),(6,3),(12,6),(2,1),(3,8),(10,9),(8,7),(1,11)):
        r=rows.pop(i)
        assert strip(r[j],gates)==no
        hist.append((j,r))
        for l,v in rows.items():
            if v[j]:
                after=[p*r[j]-q*v[j] for q,p in zip(r,v)]
                g=reduce(lambda a,b:a.gcd(b),after,nz)
                if g:
                    assert strip(g,gates)==no
                    after=[p/g for p in after]
                rows[l]=after
    assert all(not any(r) for r in rows.values())
    coords=[a.zero]*12
    coords[2],coords[5],coords[10]=a.p,a.t,a.q
    den=a.one
    for j,row in reversed(hist):
        n=-a.lift(row[-1])*den-sum((a.lift(c)*z for c,z in zip(row,coords)),a.zero)
        d=a.lift(row[j])
        g=n.gcd(d)
        n,d=n/g,d/g
        coords=[c*d for c in coords]
        den=den*d
        coords[j]=n
    return coords


def raw():
    coords=phases()
    quad=json.loads(a.qpath.read_text())
    assert hashlib.sha256(a.qpath.read_bytes()).hexdigest()=='5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    texts=quad['known_six_quadrics']+[r['quadric'] for r in quad['records']]+[quad['reflected_quadric']]
    source=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    out={}
    for i in indexes:
        q=fmpq_mpoly(texts[i-1],source)
        target=a.zero
        for m,co in q.to_dict().items():
            j,l=[v for v,n in enumerate(m[:12]) for _ in range(n)]
            h,b,t=m[12:]
            target+=co*coords[j]*coords[l]*a.x**h*a.y**b*(a.u**2+1)**t*a.u**(q.degrees()[-1]-t)
        out[i]=target
    cmat={ij:sum((a.lift(f)*z for f,z in zip(row,coords)),a.zero)
          for ij,row in zip(native.TWELVE,native.kernel()) if ij[1]<6}
    @cache
    def pf(ix):
        if not ix:
            return a.one
        return sum(((-1)**(i+1)*cmat[ix[0],ix[i]]*pf(ix[1:i]+ix[i+1:])
                    for i in range(1,len(ix))),a.zero)
    out[16]=pf(tuple(range(6)))
    return {i:strip(f,(a.u,a.u-1,a.u+1,a.C)) for i,f in out.items()}


def descend(f):
    g=f.to_dict()
    cweight=lambda m:m[4]-m[0]+m[1]+m[5]
    least=min(map(cweight,g))
    parity={(m[2]+m[5]+m[6]+m[7])%2 for m in g}
    assert len(parity)==1 and all((cweight(m)-least)%3==0 for m in g)
    ur=parity.pop()
    d=f.degrees()[6]
    v=zero
    for m,b in g.items():
        x,y,u,_,c,p,t,q=m
        v+=b*s**((u+p+t+q-ur)//2)*T**((cweight(m)-least)//3)*X**x*Y**y*Z**p*P**q*(V-1)**t*(2*(s-1))**(d-t)
    return strip(v,(s,s-1,T))


def chart(source,case):
    images=list(R.gens())
    gs=[s,s-1,T]
    selected=(3,5)
    other=4
    if case=='regular':
        gs.extend((V,V+2))
    elif case=='zero':
        images[1]=zero
        selected=(4,5)
        other=3
    elif case=='minus':
        images[1]=R.constant(-2)
        selected=(3,4)
        other=5
        gs.append(s+1)
    elif case=='minus_special':
        images[0],images[1]=R.constant(-1),R.constant(-2)
        selected=(4,5)
        other=3
    else:
        raise ValueError(case)
    q={i:f.compose(*images) for i,f in source.items()}
    rr=[]
    for j in (2,11):
        f=q[j]
        h,b=(f.derivative(i) for i in selected)
        rr.append((h,b,f-R.gen(selected[0])*h-R.gen(selected[1])*b))
    cr=cross(*rr)
    assert strip(cr[2],gs)==1
    c=reduce(lambda a,b:a.gcd(b),cr)
    nx,nz,den=(g/c for g in cr)
    out={}
    for j,f in q.items():
        if not f:
            out[j]=zero
            continue
        bl=group(f,selected)
        d=max(i+l for i,l in bl)
        z=sum((h*nx**i*nz**l*den**(d-i-l) for (i,l),h in bl.items()),zero)
        out[j]=strip(z,gs)
    return out,other,gs


def plane(f):
    assert all(not any(m[2:]) for m in f.monoms())
    return B.from_dict({m[:2]:b for m,b in f.to_dict().items()})


def det(rows):
    @cache
    def value(i,cols):
        if not cols:
            return B.constant(1)
        return sum(((-1)**j*rows[i][c]*value(i+1,cols[:j]+cols[j+1:]) for j,c in enumerate(cols)),B.constant(0))
    return value(0,tuple(range(len(rows))))


def row_span(q,other,gs,case):
    q0=q[3]
    slope=q0.derivative(6)
    assert strip(slope,gs)==1
    if case=='regular':
        mons=((0,0),(0,1),(1,0),(1,1),(1,2))
        use=(9,10,4,5,6,8,16)
        chosen=(0,1,3,4)
    else:
        mons=((0,0),(1,0),(1,1),(2,0),(2,1),(2,2)) if case=='minus' else ((0,0),(0,1),(0,2),(1,0),(1,1),(2,0))
        use=(9,10,4,5,6,8,13,14,15,16)
        chosen=(0,1,2,4) if case=='minus' else (0,1,3,4)
    mat=[]
    for j in use:
        f=strip(q[j]*slope-q0*q[j].derivative(6),gs)
        bl=group(f,(2,other))
        shifts=[i for i in (-2,-1,0,1,2) if all((a+i,b) in mons for a,b in bl)]
        assert len(shifts)==1
        h=shifts[0]
        mat.append([plane(bl.get((a-h,b),zero)) for a,b in mons])
    first=mat[:4]
    assert any(det([[r[i] for i in ix] for r in first]) for ix in itertools.combinations(range(len(mons)),4))
    # A rank bound over the generic field is a polynomial rank bound at every closed value.
    for row in mat[4:]:
        for ix in itertools.combinations(range(len(mons)),5):
            assert not det([[r[i] for i in ix] for r in first+[row]])
    gates=[plane(h) for h in gs if h.degrees()[2]==0]
    minors=[]
    for rows in itertools.combinations(mat[:-1],4):
        g=strip(det([[r[i] for i in chosen] for r in rows]),gates)
        if g and g not in minors:
            minors.append(g)
    if case=='regular':
        out=reduce(lambda a,b:a.gcd(b),(f.resultant(h,0) for f,h in itertools.combinations(minors,2)))
        assert out==vv*vv
    else:
        assert all(f.degrees()[1]<=0 for f in minors)
        assert reduce(lambda a,b:a.gcd(b),minors)==1


def verify():
    source={i:descend(f) for i,f in raw().items()}
    for case in ('regular','minus','minus_special'):
        q,var,gs=chart(source,case)
        row_span(q,var,gs,case)
    q,_,gs=chart(source,'zero')
    assert q[9]==s*s*T+2*s*T-X
    images=list(R.gens())
    images[3]=s*(s+2)*T
    p4,p13,pf=(strip(q[i].compose(*images),gs) for i in (4,13,16))
    assert strip(p13-2*p4,gs)==s*s*T+1
    p4,pf=(strip(substitute(g,2,R.constant(-1),s*s),gs) for g in (p4,pf))
    assert p4==pf and p4


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. At ratio zero, every D=0, C nonzero first-form candidate violates the principal Pfaffian condition.')
