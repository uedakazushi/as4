#!/usr/bin/env python3
"""Verify the projective directions of positive-dimensional (n,ell) fibers."""
import hashlib
import math
import resource
import signal
from functools import lru_cache

from flint import (fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpz_mpoly_ctx,
                   nmod_mpoly_ctx, nmod_poly)
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_parent_dimension_two import BASE

CERT = 'certificates/first_I_qplus_infinity_parent_dimension_one.json.gz'
SETS = ((0,1,2,3,4,5,10,7,8),(0,1,2,3,4,5,10,7,9),(2,3,5,7,8,10,11,12,14))
CONTENTS = ((10,30,8,14),(10,30,8,14),(9,28,8,16))
PRIME, KV = 65537, 4079


def assignment(weights):
    @lru_cache(None)
    def best(mask):
        h=mask.bit_count()
        if h==len(weights):
            return 0
        return max(z+best(mask | 1<<j) for j,z in enumerate(weights[h]) if not mask>>j&1)
    return best(0)


def determinant(rows, ctx, equation, fixed_terms):
    partial={0:ctx.constant(1)}
    for row in rows:
        updated={}
        for mask,minor in partial.items():
            for col,entry in enumerate(row):
                if mask>>col&1:
                    continue
                nxt=mask | 1<<col
                term=minor*entry
                if (mask>>col).bit_count()%2:
                    term=-term
                updated[nxt]=updated.get(nxt,0)+term
        stage_terms=sum(map(len,updated.values()))+sum(map(len,partial.values()))
        assert fixed_terms+stage_terms<100000
        partial={mask:poly%equation for mask,poly in updated.items()}
    return partial[511]


def verify_forms(qs):
    source=archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    matrix=source['actual_original_physical_closed_Q']
    ring=fmpq_mpoly_ctx.get(('n','s','r','l','k'))
    n=ring.gen(0)
    rows=[]
    for row in matrix:
        assert all(not x['imag'] and x['den']==[[[0,0,0,0,0],'1']] for x in row)
        rows.append([ring.from_dict({tuple(m):fmpq(z) for m,z in x['real']}) for x in row])
    for i,alpha in ((7,fmpq(7,6)),(8,fmpq(1)),(9,fmpq(5,4))):
        rows[i]=[u+alpha*n*v for u,v in zip(rows[i],rows[1])]

    def weight(poly):
        return max(m[0]+m[3] for m in poly.to_dict())

    colweights=[weight(f)-weight(rows[1][0]) for f in rows[1]]
    rowweights=[max(weight(f)-u for f,u in zip(row,colweights)) for row in rows]
    assert [sum(rowweights[i] for i in I)+sum(colweights) for I in SETS]==[14,14,17]
    top=[]
    for i,row in enumerate(rows):
        vals=[[(m,z) for m,z in x.to_dict().items() if m[0]+m[3]==rowweights[i]+colweights[j]]
              for j,x in enumerate(row)]
        scale=math.lcm(*(int(z.denominator) for entry in vals for _,z in entry))
        top.append([[(m,int(z*scale)) for m,z in entry] for entry in vals])
    del source,matrix,rows
    topterms=sum(len(x) for row in top for x in row)
    bounds=[]
    for I in SETS:
        weights=[[max((m[1] for m,z in e),default=-1000) for e in top[i]] for i in I]
        bounds.append(assignment(weights))
    assert bounds==[58,58,58]
    # The boundary form is evaluated on n=1, ell=t after extracting the
    # homogeneous part. All computations at the 59 nodes retain r,t symbolically.
    U=fmpz_mpoly_ctx.get(('r','t','k'))
    r,t,k=U.gens()
    eq=k*k+2*k-1
    boundary=(t*(t+1)*(t+r))**2
    for q,(a,b,c,d) in zip(qs,CONTENTS):
        assert a+b+c+q.degrees()[0]<=58
    for sb in range(2,61):
        specialized=[]
        for row in top:
            out=[]
            for entry in row:
                dd={}
                for m,z in entry:
                    key=m[2],m[3],m[4]
                    dd[key]=dd.get(key,0)+z*sb**m[1]
                out.append(U.from_dict(dd))
            specialized.append(out)
        weight=max(sum(abs(int(z)) for z in h.coeffs()) for row in specialized for h in row)
        assert (math.factorial(9)*(3*weight)**9).bit_length()<40000
        maxr=max(h.degrees()[0] for row in specialized for h in row)
        maxt=max(h.degrees()[1] for row in specialized for h in row)
        assert 9*(maxr+maxt)<=100
        fixed_terms=topterms+sum(len(q) for q in qs)+sum(len(x) for row in specialized for x in row)
        for I,(a,b,c,d),q in zip(SETS,CONTENTS,qs):
            fixed=q.subs({'s':sb})
            expected=U.from_dict({m[1:]:int(z) for m,z in fixed.to_dict().items()})
            assert all(z.denominator==1 for z in fixed.coeffs())
            value=determinant([specialized[i] for i in I],U,eq,fixed_terms)
            assert value==expected*(sb**a*(sb-1)**b*(sb+1)**c)*r**d*boundary


def jets(qs):
    s,r,t,k=qs[0].context().gens()

    def reverse(q,index):
        deg=q.degrees()[index]
        d={}
        for m,z in q.to_dict().items():
            e=list(m)
            e[index]=deg-e[index]
            d[tuple(e)]=z
        return q.context().from_dict(d)

    def check(axis,center,v,orders,reverse_base=False,reverse_t=False,common=False):
        for q,order in zip(qs,orders):
            if reverse_base:
                q=reverse(q,axis)
            if reverse_t:
                q=reverse(q,2)
            at=[s,r,t+v,k]
            at[axis]=at[axis]+center
            terms=q.compose(*at).to_dict()
            assert min(m[axis]+m[2] for m in terms)>=order
            if common:
                assert not any(m[axis]+m[2]==order and m[2]==0 for m in terms)
    check(1,0,0,(1,1,1))
    check(1,1,-1,(2,2,2))
    check(1,s,0,(3,2,3))
    check(0,0,0,(1,1,2))
    check(0,0,-r,(2,2,3),common=True)
    check(0,1,0,(3,2,3),reverse_t=True)
    check(0,0,0,(1,1,1),reverse_base=True)
    check(0,0,-1,(2,2,3),reverse_base=True,common=True)


def projections(qs):
    p=PRIME
    assert (KV*KV+2*KV-1)%p==0
    ctx=nmod_mpoly_ctx.get(('x','t'),p)
    xx=nmod_poly([0,1],p)
    for var,number in ((0,13),(1,11)):
        forms=[]
        for f in qs:
            data={}
            for m,z in f.to_dict().items():
                key=m[var],m[2]
                coeff=int(z.numerator)*pow(int(z.denominator),-1,p)
                data[key]=(data.get(key,0)+coeff*pow(KV,m[3],p)*pow(number,m[1-var],p))%p
            forms.append(ctx.from_dict(data))
        assert [q.degrees()[1] for q in forms]==[8,8,11]
        reduced=[]
        for other in forms[1:]:
            h=forms[0].resultant(other,1)
            assert h and h.degrees()[1]==0
            d=h.to_dict()
            v=nmod_poly([int(d.get((i,0),0)) for i in range(int(h.degrees()[0])+1)],p)
            strip=(xx**6*(xx-1)**6*(xx-number)**6 if var==0 else
                   xx*(xx-1)**4*(xx-number)**6)
            z,rem=divmod(v,strip)
            assert not rem
            reduced.append(z)
        u,v=reduced
        assert u.degree()==(104,52)[var] and u.gcd(v).degree()==0
        # For the first two octics, the weight 8-i for a nonconstant t^i
        # coefficient and weight 7 for t^0 bounds their r-resultant by 63.
        if var==1:
            weights=[]
            for f in qs[:2]:
                w=[max(m[1] for m in f.to_dict() if m[2]==i) for i in range(9)]
                weights+=[[-1000]*j+w+[-1000]*(7-j) for j in range(8)]
            assert assignment(weights)==63
        print('PASS',('s','r')[var],'projection degrees',u.degree(),v.degree(),'gcd 1')


def verify():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    cert=archive(CERT)
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==cert['source_sha256']
    ctx=fmpq_mpoly_ctx.get(('s','r','t','k'))
    qs=[fmpq_mpoly(entry,ctx) for entry in cert['normalized_top_forms']]
    assert [(tuple(q.degrees()),len(q)) for q in qs]==[((8,7,8,1),324),((8,7,8,1),326),((11,9,11,1),710)]
    verify_forms(qs)
    jets(qs)
    projections(qs)
    signal.alarm(0)
    print('PASS all positive-dimensional plane fibers lie over finitely many (s,r) or the diagonal')


if __name__=='__main__':
    verify()
