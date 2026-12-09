#!/usr/bin/env python3
"""Use ONLY those archived candidate quadrics whose exact RAW span verifies.

Generic G41 status, vanished leading coefficients, or generic membership
are never specialized as evidence. Each included quadric has a fresh
degree-two identity over the particular number field.
"""
import argparse,itertools,json,math,time
from pathlib import Path
from flint import fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_reflected_regular_points import ROOT,archive

def augment(path,out):
    start=time.monotonic();r=json.loads(path.read_text());g=fmpz_poly(r['field_polynomial']);G=fmpq_poly(g)/g.leading_coefficient();assert g.degree()<=64
    Z=fmpq_poly([]);x=fmpq_poly([0,1]);A=fmpq_poly(r['tau_numerator']);B=fmpq_poly(r['tau_denominator']);h,ib,t=B.xgcd(G);assert h.degree()==0;tau=(A*ib/h[0])%G
    mons2=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),2)];mi2={m:i for i,m in enumerate(mons2)}
    mons4=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi4={m:i for i,m in enumerate(mons4)}
    assert len(r['new_quadric_maps'])in (15,30)
    U=[];maps=[];piv=[]
    for i in range(15):
        row=[Z for j in range(45)]
        for at,v in r['sources'][710+45*i].items():
            m=list(mons4[int(at)]);m[0]-=2;assert min(m)>=0;row[mi2[tuple(m)]]=fmpq_poly(v)
        assert row[i].degree()==0 and row[i]
        c=row[i][0];U.append([v/c for v in row]);maps.append({int(a):fmpq_poly([fmpq(v)for v in vs])/c for a,vs in r['new_quadric_maps'][i].items()})
    spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');candidate=archive(spec['archive_sources'][4]['archive'])
    ctx=fmpq_mpoly_ctx.get(('k','tau'));cache={};kp={};tp={};included=[];rejected=[]
    def param(text):
        if text not in cache:
            v=Z
            for (a,b),c in fmpq_mpoly(text,ctx).to_dict().items():
                if a not in kp:kp[a]=x**a%G
                if b not in tp:tp[b]=tau**b%G
                v+=(kp[a]*tp[b]%G)*c
            cache[text]=v%G
        return cache[text]
    for j,poly in enumerate(candidate['generators']):
        if not all(sum(m)==2 for m,c in poly):continue
        row=[Z for i in range(45)]
        for m,c in poly:row[mi2[tuple(m)]]+=param(c)
        original=list(row);mapping={}
        for i in range(15):
            u=row[i]
            if not u:continue
            row=[(v-u*w)%G for v,w in zip(row,U[i])]
            for a,v in maps[i].items():mapping[a]=mapping.get(a,Z)+(u*v)%G
        if any(row):rejected.append(j);continue
        if not any(original):continue
        D=math.lcm(*(int(v.denom())for v in original));ints=[fmpz_poly(v.numer())*(D//int(v.denom()))for v in original];C=0
        for v in ints:C=math.gcd(C,abs(int(v.content())))
        lam=fmpq(D,C);ints=[v//C for v in ints]
        r['new_quadric_maps'].append({str(a):list(map(str,(v*lam%G).coeffs()))for a,v in mapping.items()if v%G})
        for m in mons2:r['sources'].append({str(mi4[tuple(x+y for x,y in zip(m,n))]):list(map(int,v.coeffs()))for n,v in zip(mons2,ints)if v})
        included.append(j)
        assert time.monotonic()-start<180,'candidate quadratic span180s gate'
    r['candidate_quadratic_span_check']={'included':included,'rejected_nonzero_exact_remainder':rejected,'generic_membership_NOT_assumed':True}
    r['max_coefficient_bits']=max(abs(int(v)).bit_length()for s in r['sources']for q in s.values()for v in q)
    r['source_terms']=sum(sum(bool(v)for v in q)for s in r['sources']for q in s.values())
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(r)+'\n')
    print('EXACT_CANDIDATE_QUADRATIC_SPAN','included',included,'rejected',rejected,'bits',r['max_coefficient_bits'],'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('profile',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args();augment(a.profile,a.output)
