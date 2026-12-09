"""Uniform dual ranks and a Koszul filtration on the diagonal secant rank-three family."""

from itertools import product
import random

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_semisimple_direct345_mixed_rank_two_pencils import adjacent


t=sp.symbols("t")
gamma=1+t*t



def uniform_lower(m, expected, unit):
    units=sp.Poly(unit,t,extension=sp.I)
    if not expected:
        return
    rng=random.Random(348)
    rows=list(range(m.rows))
    cols=list(range(m.cols))
    common=None
    for a in range(12):
        if unit.subs(t,a)==0:
            continue
        at=m.subs(t,a)
        rowp=at[rows,cols].T.rref()[1][:expected]
        rr=[rows[i] for i in rowp]
        assert len(rr)==expected
        colp=at[rr,cols].rref()[1][:expected]
        cc=[cols[i] for i in colp]
        assert len(cc)==expected
        dm=DomainMatrix.from_Matrix(m[rr,cc])
        det=dm.domain.to_sympy(dm.det())
        p=sp.Poly(det,t,extension=sp.I).monic()
        common=p if common is None else common.gcd(p)
        if common.gcd(units**common.degree()).degree()==common.degree():
            return
        rng.shuffle(rows)
        rng.shuffle(cols)
    raise AssertionError((m.shape,expected,common))


def native(rank):
    eye=sp.eye(4)
    es=eye[:,[0,3]]
    es1=eye[:,[1,2]]
    g=adjacent(es,es1,sp.eye(2))
    if rank==3:
        f=sp.Matrix([[0,0,0,1],[0,sp.I,-1,0],[0,-1,-sp.I,0],[1,0,0,0]])
        q=sp.Matrix([1,t,t,gamma])
        vv=q*q.T
        vv[1,2]+=1
        vv[2,1]+=1
        eq=[{0:1,14:-1},{5:1,11:-1},{1:sp.I,4:-1},{10:1,11:t,14:t,15:gamma}]
        piv=(0,5,4,10,2,7)
    else:
        j0=eye[:,1]-eye[:,2]
        a=eye[:,0]-eye[:,3]
        s=eye[:,1]+eye[:,2]
        d=eye[:,0]+t*eye[:,3]
        f=j0*a.T+a*j0.T
        vv=s*d.T+d*s.T
        eq=[{0:1,5:-1},{1:2,4:-2,11:-1,14:1},{11:1,14:1},{0:1,5:1,10:-2,15:-2*t}]
        piv=(0,10,1,11,2,7)
    even=f.row_join(g).col_join(g.T.row_join(vv))
    j=sp.Matrix([[0,1],[-1,0]])
    odd=(es*j*es.T).row_join(es*es1.T).col_join((-es1*es.T).row_join(es1*j*es1.T))
    flat=sp.zeros(16)
    pure=(0,1,4,5,10,11,14,15)
    mixed=(2,3,6,7,8,12,9,13)
    for ids,m in [(pure,even),(mixed,odd)]:
        for i,b in product(range(8),repeat=2):
            flat[ids[i],ids[b]]=m[i,b]
    for i,j,k,l in product(range(4),repeat=4):
        assert sp.expand(flat[4*i+j,4*k+l]-(1 if l>=2 else -1)*flat[4*l+i,4*j+k])==0
    rel=sp.zeros(16,6)
    eq += [{2:1,9:-1},{7:1,12:1}]
    for i,row in enumerate(eq):
        for k,v in row.items():
            rel[k,i]=v
    coeff=rel*rel[list(piv),:].inv()
    assert (flat-coeff*flat[list(piv),:]).applyfunc(sp.expand)==sp.zeros(16)
    return flat,coeff,piv


def compressed(mul, rules):
    # Rows are R_dual in the last two slots acting after a basis of E_{n-1}.
    rows=[]
    for i in range(mul[0].rows):
        for r in rules:
            block=sp.zeros(mul[0].cols,4)
            for pair,cf in r:
                block[:,pair%4]+=cf*mul[pair//4][i,:].T
            rows.append(list(block))
    return sp.Matrix(rows)


def checks(rank):
    unit=gamma if rank==3 else t
    flat,coeff,piv=native(rank)
    rules=[[(k,1)]+[(p,-coeff[k,j]) for j,p in enumerate(piv) if coeff[k,j]!=0]
           for k in range(16) if k not in piv]
    mat2=[coeff[[4*i+j for i in range(4)],:] for j in range(4)]
    uniform_lower(compressed(mat2,rules),20,unit)
    mat3=[sp.Matrix([[flat[p,4*j+l] for l in range(4)] for p in piv]) for j in range(4)]
    uniform_lower(compressed(mat3,rules),15,unit)
    trace=[(1,0,0,8),(2,0,1,4),(4,0,2,1),(8,0,3,2),
           (5,4,0,12),(12,8,2,5),(14,12,1,14),(15,14,0,15)]
    if rank==2:
        trace=trace[:6]+[(13,12,0,14),(14,12,1,13),(15,14,0,15)]
    ideals={0:(0,0,0,0,0)}
    spans={0:sp.zeros(0,6)}
    for m,p,i,c in trace:
        ids=[j for j in range(4) if m>>j&1]
        prod=coeff[[4*j+l for j in ids for l in range(4)],:]
        left=sp.Matrix.hstack(*(mat2[j] for j in ids))
        r,l=prod.rank(),left.rank()
        uniform_lower(prod,r,unit)
        uniform_lower(left,l,unit)
        ideals[m]=(0,len(ids),r,l,1)
        spans[m]=prod
    for m,p,i,c in trace:
        assert m==p|(1<<i) and not(p>>i&1)
        inclusion=sp.Matrix.vstack(spans[p],coeff[[4*i+j for j in range(4) if c>>j&1],:])
        assert inclusion.rank()==ideals[p][2]
        for n,hn in enumerate((1,4,6,4,1)):
            assert hn-ideals[c][n]==(ideals[m][n+1]-ideals[p][n+1] if n<4 else 0)
    print("PASS diagonal secant rank",rank,"native top, universal dual ranks 4,1 and",len(trace),"Koszul filtration steps")


if __name__=="__main__":
    for rank in (2,3):
        checks(rank)
