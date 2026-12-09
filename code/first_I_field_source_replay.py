#!/usr/bin/env python3
"""Fresh original sources evaluated directly in a rational number field.

Unlike the discovery exporter, this evaluates tau=A/B using its inverse
in QQ[k]/g and never reconstructs a denominator-cleared source column.
"""
import itertools,json,struct
from pathlib import Path
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,prepare
from first_I_other_curves_rank_bound import extra_pfaffians

def data(scratch,g,A,B):
    spec=prepare(scratch/'source');base=scratch/'source';G=fmpq_poly(g)/g.leading_coefficient();zero=fmpq_poly([]);one=fmpq_poly([1]);k=fmpq_poly([0,1]);bb=fmpq_poly(B)%G
    gg,ib,other=bb.xgcd(G);assert gg.degree()==0;ib/=gg[0];tau=(fmpq_poly(A)*ib)%G
    cache={};kp={0:one};tp={0:one}
    def param(a,b):
        key=int(a),int(b)
        if key not in cache:
            if key[0]not in kp:kp[key[0]]=(k**key[0])%G
            if key[1]not in tp:tp[key[1]]=(tau**key[1])%G
            cache[key]=(kp[key[0]]*tp[key[1]])%G
        return cache[key]
    mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi={m:i for i,m in enumerate(mons)}
    payload=(base/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;pols=[]
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,pos);pos+=8;dd={}
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));v=zero
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',payload,pos);pos+=8;v+=int(payload[pos:pos+ln])*param(ex&255,ex>>8);pos+=ln
            if v:dd[mi[m]]=v
        pols.append(dd)
    assert pos==len(payload);sources=pols[:708];wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
    for s in extra_pfaffians(base):
        dd={}
        for e,c in fmpq_mpoly(s,wc).to_dict().items():
            i=mi[e[:9]];dd[i]=dd.get(i,zero)+c*param(e[9],e[10])
        sources.append({i:v for i,v in dd.items()if v})
    pc=fmpq_mpoly_ctx.get(('k','tau'));target={}
    for text,Pw in zip(spec['A0']['linear_coefficients'],pols[708:]):
        f=fmpq_mpoly(text,pc);a=sum((c*param(i,j)for (i,j),c in f.to_dict().items()),zero)
        for i,v in Pw.items():target[i]=target.get(i,zero)+(a*v)%G
    return sources,{i:v%G for i,v in target.items()if v},spec,tau
