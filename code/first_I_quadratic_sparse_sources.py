#!/usr/bin/env python3
"""Add exact RREF quadrics over the finite number field, with source maps.

This is a change of generators, not a larger source-term budget. The
selected native input must still meet the unchanged one-million-term cap.
"""
import argparse,itertools,json,math,time
from pathlib import Path
from flint import fmpq_poly,fmpz_poly,fmpq
from first_I_reflected_regular_points import ROOT

def augment(path,out,reverse=False):
    start=time.monotonic();r=json.loads(path.read_text());g=fmpz_poly(r['field_polynomial']);d=g.degree();assert d<=64
    G=fmpq_poly(g)/g.leading_coefficient();Z=fmpq_poly([]);O=fmpq_poly([1])
    mons4=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];mi4={m:i for i,m in enumerate(mons4)}
    mons2=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),2)];mi2={m:i for i,m in enumerate(mons2)}
    assert len(r['sources'])in (710,1385)and len(mons2)==45
    Q=[]
    for a in range(15):
        assert len(set(r['source_scales'][45*a:45*(a+1)]))==1
        row=[Z for j in range(45)]
        for i,v in r['sources'][45*a].items():
            m=list(mons4[int(i)]);m[0]-=2;assert min(m)>=0;row[mi2[tuple(m)]]=fmpq_poly(v)
        Q.append(row)
    U=[list(q)for q in Q];T=[[O if i==j else Z for j in range(15)]for i in range(15)];rank=0
    def inv(v):
        h,s,t=v.xgcd(G);assert h.degree()==0;return s/h[0]
    for col in (reversed(range(45))if reverse else range(45)):
        piv=next((i for i in range(rank,15)if U[i][col]),None)
        if piv is None:continue
        U[rank],U[piv]=U[piv],U[rank];T[rank],T[piv]=T[piv],T[rank]
        u=inv(U[rank][col]);U[rank]=[(v*u)%G for v in U[rank]];T[rank]=[(v*u)%G for v in T[rank]]
        for i in range(15):
            if i==rank or not U[i][col]:continue
            u=U[i][col];U[i]=[(v-u*w)%G for v,w in zip(U[i],U[rank])];T[i]=[(v-u*w)%G for v,w in zip(T[i],T[rank])]
        rank+=1
        print('QUADRATIC_RREF_PIVOT',rank,'column',col,'seconds',time.monotonic()-start,flush=True)
        assert time.monotonic()-start<180,'exact quadratic-basis180s gate'
        if rank==15:break
    assert rank==15,'this source change requires exact quadratic rank15'
    for i in range(15):
        for j in range(45):assert sum((T[i][a]*Q[a][j]for a in range(15)),Z)%G==U[i][j]
    maps=r.get('new_quadric_maps',[])
    for i in range(15):
        D=math.lcm(*(int(v.denom())for v in U[i]));ints=[fmpz_poly(v.numer())*(D//int(v.denom()))for v in U[i]];C=0
        for v in ints:C=math.gcd(C,abs(int(v.content())))
        assert C;lam=fmpq(D,C);ints=[v//C for v in ints]
        maps.append({str(a):list(map(str,(T[i][a]*lam*fmpq(r['source_scales'][45*a])).coeffs()))for a in range(15)if T[i][a]})
        for m in mons2:
            r['sources'].append({str(mi4[tuple(x+y for x,y in zip(m,n))]):list(map(int,v.coeffs()))for n,v in zip(mons2,ints)if v})
    r['new_quadric_maps']=maps;r['new_source_layout']={'base':710,'multiples_per_quadric':45,'maps_to_original_RAW_sources':True}
    r['status']='EXACT_FIELD_RREF_SOURCES_INPUT_ONLY_NOT_PA0_MEMBERSHIP'
    r['max_coefficient_bits']=max(abs(int(v)).bit_length()for s in r['sources']for q in s.values()for v in q)
    r['source_terms']=sum(sum(bool(v)for v in q)for s in r['sources']for q in s.values())
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(r)+'\n')
    print('EXACT_RREF_QUADRICS_ADDED','sources',len(r['sources']),'bits',r['max_coefficient_bits'],'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('profile',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--reverse',action='store_true');a=ap.parse_args();augment(a.profile,a.output,a.reverse)
