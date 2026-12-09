#!/usr/bin/env python3
"""Account for the entire r=-1 projection using scalar grids of four plane forms."""
from functools import lru_cache
from math import comb
import resource
import signal
from flint import fmpq, fmpq_mat, fmpq_poly, nmod_mat, nmod_poly

P,K=65537,4079
BIDEGREES=[(18,28),(19,29),(19,30),(21,31)]
ZERO=(fmpq(0),fmpq(0))
ONE=(fmpq(1),fmpq(0))


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def negate(a):
    return -a[0],-a[1]


def scale(a,c):
    return a[0]*c,a[1]*c


def multiply(a,b):
    u,v=a
    x,y=b
    return u*x+v*y,u*y+v*x-2*v*y


def inverse(a):
    u,v=a
    norm=u*u-2*u*v-v*v
    assert norm
    return (u-2*v)/norm,-v/norm


def trimmed(poly):
    a=list(poly)
    while a and a[-1]==ZERO:a.pop()
    return a


def field_gcd(a,b):
    a,b=trimmed(a),trimmed(b)
    while b:
        inv=inverse(b[-1])
        while len(a)>=len(b):
            j=len(a)-len(b)
            lead=negate(multiply(a[-1],inv))
            for i,c in enumerate(b):a[i+j]=add(a[i+j],multiply(lead,c))
            a=trimmed(a)
        a,b=b,a
    if not a:return a
    inv=inverse(a[-1])
    return [multiply(c,inv) for c in a]


@lru_cache(None)
def dual_weights(d,center,precision):
    # Rows return Taylor coefficients or, at infinity, the reversed coefficients
    # of the degree-d homogeneous polynomial, from the d+1 values at 3,...,3+d.
    x=fmpq_poly([0,1])
    whole=fmpq_poly([1])
    for t in range(3,d+4):whole*=x-t
    arr=[[0]*(d+1) for _ in range(precision)]
    for j,t in enumerate(range(3,d+4)):
        base=whole//(x-t)
        base=base/base(t)
        if center is not None:base=base(x+center)
        for i in range(precision):arr[i][j]=base[d-i if center is None else i]
    return fmpq_mat(arr)


def jet(table,degree,c,d,precision=18):
    dv,db=degree
    V=dual_weights(dv,c,precision)
    B=dual_weights(db,d,precision).transpose()
    parts=[V*table[i]*B for i in (0,1)]
    return {(i,j):(parts[0][i,j],parts[1][i,j]) for i in range(precision) for j in range(precision-i)
            if parts[0][i,j] or parts[1][i,j]},precision


def jet_order(qq):
    q,precision=qq
    value=min((i+j for i,j in q),default=precision)
    assert value<precision
    return value


def tangent(q):
    terms,_=q
    h=jet_order(q)
    return [terms.get((i,h-i),ZERO) for i in range(h+1)]


def blow(qq,direction):
    q,precision=qq
    h=jet_order(qq)
    out={}
    for (i,j),c in q.items():
        if direction is None:
            a,b=i+j-h,j
            if a+b<precision-h:out[a,b]=c
            continue
        b=i+j-h
        for a in range(i+1):
            if a+b>=precision-h:continue
            loc=a,b
            out[loc]=add(out.get(loc,ZERO),scale(c,comb(i,a)*direction**(i-a)))
    return {m:v for m,v in out.items() if v!=ZERO},precision-h


def local_bounds(tables):
    def J(i,x,y):return jet(tables[i],BIDEGREES[i],x,y)
    for y in (0,1,2,None):
        assert jet_order(J(0,3,y))==0
    # At B=0, the squarefree quartic of tangent slopes gives four distinct
    # points of the exceptional line over the algebraic closure.
    f=J(0,0,0)
    g=J(1,0,0)
    shared=field_gcd(tangent(f),tangent(g))
    derivative=[scale(c,j) for j,c in enumerate(shared) if j]
    assert len(shared)==5 and len(field_gcd(shared,derivative))==1
    b0=[jet_order(f)*jet_order(g)+4+jet_order(J(0,None,0))*jet_order(J(1,None,0))]
    b0 += [jet_order(f)*jet_order(J(i,0,0)) for i in [2,3]]
    # At B=1 use the point at infinity in v.
    b1=[jet_order(J(0,None,1))*jet_order(J(i,None,1)) for i in [1,2,3]]
    # At B=2 use v=-1 and in the first two pairs the common direction 1/3.
    f=J(0,-1,2)
    b2=[]
    for i in [1,2,3]:
        g=J(i,-1,2)
        local=jet_order(f)*jet_order(g)
        if i<3:
            local+=jet_order(blow(f,fmpq(1,3)))*jet_order(blow(g,fmpq(1,3)))
        b2.append(local)
    # At B=infinity the last pair needs the three first blowup directions.
    f=J(0,-1,None)
    binf=[jet_order(f)*jet_order(J(i,-1,None)) for i in [1,2]]
    g=J(3,-1,None)
    score=jet_order(f)*jet_order(g)
    for slope in (0,1,None):
        fb,gb=blow(f,slope),blow(g,slope)
        score+=jet_order(fb)*jet_order(gb)
        if slope==1:
            assert jet_order(fb)==jet_order(gb)==1
            p,q=tangent(fb),tangent(gb)
            assert multiply(p[0],q[1])==multiply(p[1],q[0])
            score+=1
    binf.append(score)
    bounds=[min(row) for row in (b0,b1,b2,binf)]
    assert bounds==[174,121,101,115]
    return bounds


def mod(c):
    return int(c.p)*pow(int(c.q),-1,P)%P


def interp_inv(d):
    return nmod_mat([[pow(x,j,P) for j in range(d+1)] for x in range(3,d+4)],P).inv()


def sections(grid,deg):
    dv,db=deg
    M=nmod_mat([[(mod(grid[0][i,j])+K*mod(grid[1][i,j]))%P for j in range(db+1)]
                for i in range(dv+1)],P)
    values=M*interp_inv(db).transpose()
    return [nmod_poly([int(values[i,j]) for j in range(db+1)],P) for i in range(dv+1)]


def residual_rank(tables,bounds):
    assert (K*K+2*K-1)%P==0
    data=[sections(grid,d) for grid,d in zip(tables,BIDEGREES)]
    iv=[interp_inv(dv) for dv,db in BIDEGREES]
    degree=[18*db+28*dv-sum(bounds) for dv,db in BIDEGREES[1:]]
    assert degree==[543,561,635]
    N=900
    rows=[]
    for y in range(3,P-1):
        source=[]
        for cols,inverse in zip(data,iv):
            v=inverse*nmod_mat([[int(q(y))] for q in cols],P)
            source.append(nmod_poly([int(x) for x in v.entries()],P))
        if any(g.degree()!=d[0] for g,d in zip(source,BIDEGREES)):continue
        unit=pow(pow(y,bounds[0],P)*pow(y-1,bounds[1],P)*pow(y-2,bounds[2],P)%P,-1,P)
        row=[]
        for d,g in zip(degree,source[1:]):
            val=int(source[0].resultant(g))*unit%P
            for j in range(N-d+1):
                row.append(val)
                val=val*y%P
        rows.append(row)
        if len(rows)==N+1:break
    mat=nmod_mat(rows,P)
    assert (mat.nrows(),mat.ncols(),mat.rank())==(901,964,901)


def verify(grids):
    tables=[]
    for grid,(dv,db) in zip(grids,BIDEGREES,strict=True):
        tables.append([fmpq_mat([[fmpq(grid[i][j][h]) for j in range(db+1)] for i in range(dv+1)])
                       for h in [0,1]])
    bounds=local_bounds(tables)
    residual_rank(tables,bounds)
    print('PASS full r=-1 q+ AS exclusion: exact boundary orders',bounds,
          'and surjective special residual map 901 x 964 of rank 901')


def main():
    from verify_first_I_ex269_rminus_plane import grids
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    data=grids()
    verify([data[i] for i in (0,1,2,4)])


if __name__=='__main__':main()
