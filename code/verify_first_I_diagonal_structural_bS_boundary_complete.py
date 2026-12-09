#!/usr/bin/env python3
"""Projective 720-point intersection and six exact local lengths excluding b=s+1."""
from itertools import combinations
from math import gcd
from pathlib import Path
import gzip
import hashlib
import json
import resource
import signal

from flint import fmpq_mpoly_ctx, nmod_mat, nmod_mpoly_ctx

BASE = Path(__file__).resolve().parents[1]/'certificates'
PRIME, ROOT_K = 65537,4079
N = 720
QC = fmpq_mpoly_ctx.get(('s','r','k'))
FC = nmod_mpoly_ctx.get(('s','r'),PRIME)
JETS = [(0,0,19,64),(1,1,19,108),(1,-1,9,29),(None,None,21,77),
        (0,None,3,2),(None,0,2,1)]


def read(name,digest):
    raw = (BASE/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digest
    return json.loads(gzip.decompress(raw))


def sources():
    plane = read('first_I_qplus_bS_parentdimension_finite.json.gz',
                 '14da3353fd0f2d6b91a7c30ca3f9543121deff9c20d22f7af8a8c61d2ff2ed12')
    conic = read('first_I_qplus_bS_parentdimension_cofactor_conic.json.gz',
                 'f3ed950d296bccbbcbe3f1543b6a35f8ae76818af6fcae2e9231bccd9e45c914')
    result = []
    for row in [*plane,conic['primitive_conic']]:
        common = gcd(*(c for i,j,k,c in row))
        assert common and common%PRIME
        terms = {(i,j,k):c//common for i,j,k,c in row}
        assert len(terms)==len(row) and all(2*i+j<=100 and k<=1 for i,j,k in terms)
        result.append(QC.from_dict(terms))
    assert [tuple(q.degrees()[:2]) for q in result]==[(18,20),(18,20),(34,27)]
    return result


def special_fibre(q):
    assert (ROOT_K**2+2*ROOT_K-1)%PRIME==0
    D = {}
    for (i,j,k),c in q.to_dict().items():
        assert c.q==1
        D[i,j]=(D.get((i,j),0)+int(c.p)*ROOT_K**int(k))%PRIME
    return FC.from_dict(D)


def mobius(g,i,a,b):
    # Pull back by z=(a*u+b)/(u+1), including the point at infinity.
    u = FC.gens()[i]
    d = int(g.degrees()[i])
    images = FC.constant(0)
    coeffs = g.to_dict()
    for j in range(d+1):
        h = FC.from_dict({tuple(0 if n==i else v for n,v in enumerate(m)):c
                          for m,c in coeffs.items() if m[i]==j})
        images += h*(a*u+b)**j*(u+1)**(d-j)
    return images


def border_operator(F,G,axis):
    # In the 36x20 box reduce r^20 via s^i F,s^i G. In the 18x40 box
    # reduce s^18 via r^j F,r^j G. The coefficient blocks are Sylvester matrices.
    d,e = (36,20) if axis==1 else (18,40)
    result = nmod_mat(N,N,PRIME)
    border,columns = [],[]
    for i in range(d):
        for j in range(e):
            u,v = i+(axis==0),j+(axis==1)
            if u<d and v<e:
                result[u*e+v,i*e+j]=1
            else:
                border.append((u,v))
                columns.append(i*e+j)
    pos = {m:i for i,m in enumerate(border)}
    high,low=[],[]
    for f in (F,G):
        for h in range(18 if axis==1 else 20):
            top,row = [0]*len(border),[0]*N
            for (a,b),z in f.to_dict().items():
                u,v=a+(h if axis==1 else 0),b+(h if axis==0 else 0)
                if (u,v) in pos:
                    top[pos[u,v]]=int(z)
                else:
                    row[u*e+v]=-int(z)%PRIME
            high.append(top)
            low.append(row)
    block = nmod_mat(high,PRIME)
    assert block.det()
    reduction = block.solve(nmod_mat(low,PRIME))
    for i,col in enumerate(columns):
        for j in range(N):
            result[j,col]=reduction[i,j]
    return result


def polynomial_on_one(g,S,R):
    D=g.to_dict()
    out=nmod_mat(N,1,PRIME)
    for i in range(int(g.degrees()[0]),-1,-1):
        v=nmod_mat(N,1,PRIME)
        for j in range(int(g.degrees()[1]),-1,-1):
            v=R*v
            if (i,j) in D:
                v[0,0]+=D[i,j]
        out=S*out+v
    return out


def special_length(source):
    signal.alarm(120)
    F,G,C=[mobius(mobius(special_fibre(q),0,2,3),1,5,7) for q in source]
    assert [tuple(q.degrees()) for q in (F,G,C)]==[(18,20),(18,20),(34,27)]
    R=border_operator(F,G,1)
    T=nmod_mat(N,N,PRIME)
    for i in range(18):
        v=nmod_mat(N,1,PRIME)
        v[i*20,0]=1
        for j in range(40):
            for ix,z in enumerate(v.entries()):
                T[ix,40*i+j]=z
            v=R*v
    del R
    SB=border_operator(F,G,0)
    U=T*SB
    del SB
    Tinv=T.inv()
    del T
    S=U*Tinv
    del U,Tinv
    R=border_operator(F,G,1)
    # Check commutation in narrow blocks, keeping fewer than 2M matrix cells.
    for j in range(0,N,20):
        rc=nmod_mat(N,20,[R[i,h] for i in range(N) for h in range(j,j+20)],PRIME)
        sc=nmod_mat(N,20,[S[i,h] for i in range(N) for h in range(j,j+20)],PRIME)
        assert S*rc==R*sc
    assert all(not any(polynomial_on_one(q,S,R).entries()) for q in (F,G))
    w=polynomial_on_one(C,S,R)
    action=nmod_mat(N,N,PRIME)
    unit=nmod_mat(N,1,PRIME)
    unit[0,0]=1
    for i in range(36):
        v=w
        test=unit
        for j in range(20):
            assert test[20*i+j,0]==1 and sum(bool(z) for z in test.entries())==1
            for h,z in enumerate(v.entries()):
                action[h,20*i+j]=z
            v=R*v
            test=R*test
        w=S*w
        unit=S*unit
    del S,R
    rank=action.rank()
    assert rank==439
    return N-rank


def jet_coefficients(g,a,b,N):
    ds,dr=map(int,g.degrees()[:2])
    D={(ds-i if a is None else i,dr-j if b is None else j,k):c
       for (i,j,k),c in g.to_dict().items()}
    s,r,k=QC.gens()
    polynomial=QC.from_dict(D).compose(s+(a or 0),r+(b or 0),k)
    return {(int(i),int(j),int(k)):int(c) for (i,j,k),c in polynomial.to_dict().items()
            if i+j<N}


def jet_length(source,a,b,N):
    signal.alarm(120)
    mons=[(i,d-i,k) for d in range(N) for i in range(d+1) for k in range(2)]
    index={v:i for i,v in enumerate(mons)}
    polynomials=[jet_coefficients(q,a,b,N) for q in source]
    pivots={}
    count=0
    def insert(row):
        nonlocal count
        while row:
            col=min(row)
            leading=row[col]
            if col not in pivots:
                factor=gcd(*row.values())
                pivots[col]={j:c//factor for j,c in row.items()}
                count+=len(row)
                return
            choice=pivots[col]
            factor=gcd(leading,choice[col])
            x,y=choice[col]//factor,leading//factor
            rem={j:y0*x for j,y0 in row.items()}
            for j,c in choice.items():
                rem[j]=rem.get(j,0)-y*c
            rem={j:c for j,c in rem.items() if c}
            assert all(abs(c).bit_length()<=40000 for c in rem.values())
            if rem:
                factor=gcd(*rem.values())
                rem={j:c//factor for j,c in rem.items()}
            row=rem
    for d in range(N):
        for u in range(d+1):
            v=d-u
            for q in polynomials:
                row={}
                times_k={}
                for (i,j,k),c in q.items():
                    if i+j+d>=N:continue
                    pos=index[i+u,j+v,0]
                    row[pos+k]=c
                    if k:
                        times_k[pos]=c
                        times_k[pos+1]=times_k.get(pos+1,0)-2*c
                    else:
                        times_k[pos+1]=times_k.get(pos+1,0)+c
                insert(row)
                insert({j:c for j,c in times_k.items() if c})
    assert count+sum(map(len,polynomials))<=100000 and len(pivots)%2==0
    return (len(mons)-len(pivots))//2


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    src=sources()
    upper=special_length(src)
    print(f'Finite-field projective residual length {upper}',flush=True)
    total=0
    for a,b,N,expected in JETS:
        length=jet_length(src,a,b,N)
        assert length==expected
        print(f'Exact characteristic-zero jet at {(a,b)}, cutoff {N}, length {length}',flush=True)
        total+=length
    assert upper==total==281
    print('PASS all projective length accounted for on forbidden boundary: b=s+1 AS empty')


if __name__=='__main__':
    main()
