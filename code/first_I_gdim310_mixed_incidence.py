"""Native joint coefficient maps for first form I, first +i and second arbitrary ratio ij."""
import itertools
import json
from functools import cache,reduce
from math import prod

from flint import fmpq_mpoly_ctx,fmpq_mpoly

import verify_first_I_gdim306_positive_moving_parent as first
import verify_first_I_gdim307_positive_distinct_roots_empty as joint

B=fmpq_mpoly_ctx.get(('h','p','u','A','C','j'))
h,p,u,A,C,j=B.gens()
O,Z=B.constant(1),B.constant(0)
BASE=(h,u,u-1,u+1)


def strip(row,units):
    common=reduce(lambda a,b:a.gcd(b),(v for v in row if v),Z)
    if not common:
        return row
    multiple=O
    for factor in units:
        while not common%factor:
            common=common/factor
            multiple*=factor
    return [v/multiple for v in row]


def transform(polys,images):
    degrees=[max([v.degrees()[i] for v in polys if v]+[0]) for i in range(len(images))]
    return [sum((q*prod(n**e*d**(t-e) for (n,d),t,e in zip(images,degrees,m)) for m,q in v.to_dict().items()),Z) for v in polys]


@cache
def source():
    M,Bv=first.incidence(first.kernel(),first.frame(),(first.A,first.ZERO,first.C,first.ONE),first.ONE,(0,2))
    _,used=first.eliminate(M,Bv,first.PIVOTS[0]); first_frame=joint.backsolve(used,[1,4,5,6,7,8,12],first.ZERO,first.ONE)[:12]
    original=transform(sum(first_frame,[]),[(1-h*h*p,h),(h-p,O),(u,O),(h,u),(h*p,u)])
    arr=strip(original,BASE); theta=[arr[i:i+7] for i in range(0,len(arr),7)]
    D=json.loads(first.DATA.read_text()); base=[(1-h**2*p,h),(h-p,O),(u*u+1,u)]
    entries=transform([fmpq_mpoly(q,first.ORIGINAL) for row in D['global_kernel_numerator'] for q in row],base)
    coeff=[entries[i:i+12] for i in range(0,len(entries),12)]
    Ccy={ix:[sum((a*b[k] for a,b in zip(row,theta)),Z) for k in range(7)] for ix,row in zip(first.TWELVE,coeff)}
    frame=first.frame(); word_data=transform(sum(frame,[]),[(1-h*h*p,h),(h-p,O),(u,O),(O,O),(O,O)])
    F=[word_data[i:i+12] for i in range(0,len(word_data),12)]
    marked=(Z,O,-u,Z)
    def contract(w):
        return [sum((v*e*c for (v,e),c in zip(itertools.product(marked,w),col) if v and e and c),Z) for col in zip(*F)]
    pos=contract((A,Z,C,O)); par=[a*(-j if i<6 else O) for i,a in enumerate(pos)]
    left,right=contract((O,Z,Z,Z)),contract((Z,Z,O,Z))
    eq=[[Z]*7 for i in range(12)]; beta=[Z]*7
    for (i,t),coef in Ccy.items():
        pair=(left[i]*right[t]-left[t]*right[i])*(int(t<6)-int(i>=6))
        for m,s in enumerate(coef):
            eq[i][m]+=par[t]*s;eq[t][m]-=par[i]*s; beta[m]+=pair*s
    return [strip(r,BASE) for r in eq+[beta]],theta


def specialize(rows,images,units):
    return [strip(transform(r,images),units) for r in rows]


def eliminate(rows,units):
    leftover={n:r for n,r in enumerate(rows)}; positions=list(range(6));pivots=[]
    while True:
        choices=[(len(r[i]),sum(map(len,r)),n,i) for n,r in leftover.items() for i in positions if r[i] and strip([r[i]],units)[0].is_constant()]
        if not choices:
            break
        _,_,n,i=min(choices); r=leftover.pop(n);positions.remove(i);pivots.append((i,r))
        for k,v in leftover.items():
            if v[i]:
                leftover[k]=strip([r[i]*a-v[i]*b for a,b in zip(v,r)],units)
    return {k:v for k,v in leftover.items() if any(v)},positions,pivots


def normal(row,pivots,units):
    for i,r in pivots:
        if row[i]:
            row=strip([r[i]*a-row[i]*b for a,b in zip(row,r)],units)
    return row


def ratio_is_unit(actual,expected,units):
    q,e=divmod(actual,expected)
    return not e and bool(q) and strip([q],units)[0].is_constant()


def check_zero_P(images,remaining,pivots,units):
    _,raw=source(); frame=transform(sum(raw,[]),images); sub=joint.backsolve(pivots,remaining+[6],Z,O)
    cols=len(remaining)+1;out=strip([sum((r*sub[k][l] for k,r in enumerate(frame[i:i+7])),Z)for i in range(0,len(frame),7)for l in range(cols)],units)
    S=fmpq_mpoly_ctx.get(B.names()+tuple('t'+str(i) for i in range(cols)));gens=S.gens()[-cols:];zero=S.constant(0)
    lift=lambda f:S.from_dict({m+(0,)*cols:q for m,q in f.to_dict().items()})
    phases=[sum((lift(v)*z for v,z in zip(out[i:i+cols],gens)),zero) for i in range(0,len(out),cols)]
    assert any(phases)
    hnum,hden=images[0];pn,pd=images[1];un,ud=images[2]; nx=hden*hden*pd-hnum*hnum*pn;dx=hnum*hden*pd;ny=hnum*pd-pn*hden;dy=hden*pd
    D=json.loads(first.DATA.read_text());allrows=D['global_kernel_numerator']; subset=[(ix,row) for ix,row in zip(first.TWELVE,allrows)if ix[1]<6]
    flat=transform([fmpq_mpoly(v,first.ORIGINAL)for ix,row in subset for v in row],[(nx,dx),(ny,dy),(un*un+ud*ud,un*ud)])
    mat={ix:sum((lift(z)*v for z,v in zip(flat[12*i:12*i+12],phases)),zero) for i,(ix,row) in enumerate(subset)}
    @cache
    def pf(ix):
        if not ix:return S.constant(1)
        return sum(((-1)**(k+1)*mat[ix[0],ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero)
    assert not pf(tuple(range(6)))
