#!/usr/bin/env python3
"""Exclude the full E branch of the first-form ordinary projective boundary."""
import itertools
import resource
import signal
from functools import reduce
from flint import fmpq_poly
import verify_first_I_strategy308_boundary_phase_trichotomy as a
import verify_first_I_strategy310_boundary_V_empty as b
from verify_first_I_strategy309_boundary_H_empty import substitute,cross

strip,group=a.strip,a.group
s,k,V,T,_=a.B.gens()
G=k**3-k*k+3*k-1
curve=s*(k**5-2*k**4+4*k**3-4*k*k-k-2)-(k*k-1)*(k*k+3)
regular=(s,s-1,k,k-1,k+1,V,a.H,T)
chosen=(1,2,3,4,6,8,9,10,11)


def phase_cofactors(q):
    mats=[]
    for i in (1,2,11):
        row=group(q[i],(0,1,5))
        mats.append([row[m] for m in ((1,0,0),(0,1,0),(0,0,1),(0,0,0))])
    def descend(f):
        f=strip(f,a.units)
        if not f:
            return a.B.constant(0)
        d=f.degrees()[6]
        parity={(m[2]+m[6])%2 for m in f.monoms()}
        assert len(parity)==1
        ur=parity.pop()
        out=a.B.constant(0)
        for m,h in f.to_dict().items():
            assert m[4]%3==0
            out+=h*s**((m[2]+m[6]-ur)//2)*k**m[3]*T**(m[4]//3)*(V-1)**m[6]*(2*(s-1))**(d-m[6])
        return strip(out,regular)
    return [descend(a.det([r[:j]+r[j+1:] for r in mats])) for j in range(3)]


def recover_curve(q):
    cof=phase_cofactors(q)
    # E is known to vanish after the H and V exclusions.
    m=a.E.derivative(2)
    c=a.E-m*V
    assert m==s*(k*k-1)*G
    special=c%G
    assert special==2*(k+1)*(s*k-s-1)
    sk=-(k*k+3)/2
    assert not (sk*(k-1)-1)%G
    closed=[f.compose(sk,k,V,T,a.B.constant(0))%G for f in cof]
    r=closed[1]
    d=r.derivative(2)
    assert d and d.gcd(G)==1 and r.degrees()[2]==1
    val=substitute(closed[0],2,V*d-r,d)%G
    assert val/T and (val/T).gcd(G)==1 and (val/T).degrees()[3]==0
    gates=[s,s-1,k,k-1,k+1,G,T]
    for g in (V,a.H):
        gates.extend(f for f,e in substitute(g,2,-c,m).factor()[1])
    cut=[strip(substitute(f,2,-c,m),gates) for f in cof]
    assert reduce(lambda a,b:a.gcd(b),cut)==curve
    reduced=[f/curve for f in cut]
    l=reduced[1]
    assert l==s*(k*k-k+1)+(k*k-2*k+3)/2
    res=l.resultant(reduced[0],0).gcd(l.resultant(reduced[2],0))
    assert res==(k*k-2*k+3)*G**3
    assert (k*k-k+1).gcd(k*k-2*k+3)==1
    m=curve.derivative(0)
    n=m*s-curve
    assert m.gcd(n)==1
    vn=(k+1)**2*(k*k-k+2)
    vd=(k-1)*G
    assert not substitute(substitute(a.E,2,vn,vd),0,n,m)
    # The trace coordinates determine theta_5/u with no untested denominator.
    tn=(3*k**3-3*k*k+7*k+1)*m
    td=-2*(k-1)*(k*k-2*k-1)*G**2
    assert (vn-vd)*m*td==2*(n-m)*vd*tn
    for g in (m,n,n-m,vn,vd,(k*k-1)*vn+2*k*vd):
        gates.extend(f for f,e in g.factor()[1])
    assert strip(td,gates)==1


def raw_curve(q):
    r=b.R
    s,k,T,X,Y,Z,P=r.gens()
    k0=a.k
    m=k**5-2*k**4+4*k**3-4*k*k-k-2
    n=(k*k-1)*(k*k+3)
    m0=k0**5-2*k0**4+4*k0**3-4*k0*k0-k0-2
    na=(3*k0**3-3*k0*k0+7*k0+1)*m0
    dd=-2*(k0-1)*(k0*k0-2*k0-1)*(k0**3-k0*k0+3*k0-1)**2
    v=(k+1)**2*(k*k-k+2)
    vd=(k-1)*(k**3-k*k+3*k-1)
    gs=[s,s-1,k,k-1,k+1,T]
    for f in (m,n,n-m,v,vd,v*(k*k-1)+2*k*vd):
        gs.extend(z for z,e in f.factor()[1])
    pre=a.units+tuple(z for z,e in dd.factor()[1])
    out={}
    for i in chosen:
        h=b.descent(strip(substitute(q[i],6,a.u*na,dd),pre))
        hh=substitute(h,0,n,m)
        assert hh.degrees()[1]<=100
        f=strip(hh,gs)
        # Use Y*=T*Y, Z*=T*Z for the two linear coefficient columns.
        d=min(m[2]-m[4]-m[5] for m in f.monoms())
        out[i]=r.from_dict({m[:2]+(m[2]-m[4]-m[5]-d,)+m[3:]:v for m,v in f.to_dict().items()})
    return out,gs


def upoly(f):
    assert all(not any(m[:1]+m[2:]) for m in f.monoms())
    dd=f.to_dict()
    return fmpq_poly([dd.get((0,i,0,0,0,0,0),0) for i in range(f.degrees()[1]+1)])


def five_rows(q,gs,F=None):
    r=b.R
    s,k,T,X,Y,Z,P=r.gens()
    mod=(lambda h:h%F) if F is not None else (lambda h:h)
    q={i:mod(f) for i,f in q.items()}
    first,second,remain=(X,Y,Z) if F is not None else (X,Z,Y)
    ein=(3,4) if F is not None else (3,5)
    eleft=5 if F is not None else 4
    bs=[]
    for i in (1,2,11):
        f=q[i]
        a0,b0=f.derivative(ein[0]),f.derivative(ein[1])
        bs.append((a0,b0,f-first*a0-second*b0))
    allcross=[[mod(z) for z in cross(f,g)] for f,g in itertools.combinations(bs,2)]
    delta=k**7-2*k**6+9*k**5-12*k**4+15*k**3-14*k*k+7*k-12
    if F is None:
        assert strip(b.gcd([t[2] for t in allcross]),gs)==delta
        assert all(upoly(t[2]) for t in allcross)
        gs=gs+[delta]
        nu,nw,den=[z/b.gcd(allcross[0]) for z in allcross[0]]
        for u,w,d in allcross:
            assert u*den==d*nu and w*den==d*nw
        assert strip(den,gs)==1
    else:
        nu,nw,den=allcross[0]
        assert den and upoly(den).gcd(upoly(F))==1
    def project(f):
        blocks=group(f,ein)
        d=max(i+j for i,j in blocks)
        g=sum((z*nu**i*nw**j*den**(d-i-j) for (i,j),z in blocks.items()),r.constant(0))
        assert g.degrees()[1]<=100
        return mod(g) if F is not None else strip(g,gs)
    original={i:project(q[i]) for i in (3,4,6,8,9,10)}
    out=[original[9],original[10]]
    for i in (6,8,4):
        f,g=original[3],original[i]
        fp,gp=f.derivative(6),g.derivative(6)
        if F is None:
            G=fp.gcd(gp)
            h=strip(f*(gp/G)-g*(fp/G),gs)
        else:
            h=mod(f*gp-g*fp)
        out.append(h)
    mons=((0,0),(0,1),(1,0),(1,1),(1,2)) if F is None else ((0,0),(1,0),(1,1),(2,0),(2,1),(2,2))
    mat=[]
    for h in out:
        imgs=list(r.gens())
        imgs[eleft]=remain*T
        h=mod(h.compose(*imgs))
        h=strip(h,gs) if F is None else strip(h,(T,))
        g=group(h,(2,eleft))
        assert set(g)==set(mons)
        mat.append([upoly(g[m]) for m in mons])
    return mat,list({str(upoly(f)):upoly(f) for f in gs if not any(f.degrees()[i]>0 for i in (0,2,3,4,5,6))}.values())


def triangular(mat,units):
    rows=[r.copy() for r in mat]
    for j in (4,3,2,1):
        while sum(bool(r[j]) for r in rows)>1:
            i=min((i for i,r in enumerate(rows) if r[j]),key=lambda i:(rows[i][j].degree(),max(f.degree() for f in rows[i])))
            a=rows[i]
            for h,r in enumerate(rows):
                if h==i or not r[j]:
                    continue
                q,_=divmod(r[j],a[j])
                out=[x-q*y for x,y in zip(r,a)]
                assert max(z.degree() for z in out)<=100
                g=b.gcd(out)
                if g:
                    keep=g
                    for f in units:
                        while not keep%f:
                            keep=keep//f
                    rem=g//keep
                    out=[z//rem for z in out]
                    leading=next(z.leading_coefficient() for z in out if z)
                    out=[z/leading for z in out]
                rows[h]=out
            rows=[r for r in rows if any(r)]
        rows=[r for r in rows if not r[j]]
    assert len(rows)==1
    r=rows[0][0]
    return r/r.leading_coefficient()


def kernel_vector(mat,F):
    fac=F.factor()[1]
    assert len(fac)==1 and fac[0][1]==1 and fac[0][0].degree()==F.degree()
    rows=[[f%F for f in r] for r in mat]
    piv=[]
    for j in range(len(mat[0])):
        i=len(piv)
        ix=next((h for h in range(i,len(rows)) if rows[h][j]),None)
        if ix is None:
            continue
        rows[i],rows[ix]=rows[ix],rows[i]
        g,inv,_=rows[i][j].xgcd(F)
        assert g==1
        rows[i]=[z*inv%F for z in rows[i]]
        for h,r in enumerate(rows):
            if h!=i:
                rows[h]=[(z-r[j]*y)%F for z,y in zip(r,rows[i])]
        piv.append(j)
    free=[i for i in range(len(mat[0])) if i not in piv]
    assert len(free)==1
    v=[fmpq_poly([1]) for r in mat[0]]
    for i,j in enumerate(piv):
        v[j]=-rows[i][free[0]]
    return v


def verify():
    q=a.original_q()
    recover_curve(q)
    source,units=raw_curve(q)
    mat,gs=five_rows(source,units)
    f=triangular(mat,gs)
    assert f.degree()==32
    v=kernel_vector(mat,f)
    assert (v[0]*v[3]-v[1]*v[2])%f and (v[0]*v[4]-v[1]*v[3])%f
    k=b.k
    delta=k**7-2*k**6+9*k**5-12*k**4+15*k**3-14*k*k+7*k-12
    mat,_=five_rows(source,units,delta)
    v=kernel_vector(mat,upoly(delta))
    assert v[0] and not v[1]


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. Every D=0 marked boundary with A=1 and C*k*(k^2-1) nonzero is empty.')
