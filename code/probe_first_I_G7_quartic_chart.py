#!/usr/bin/env python3
"""Finite-field discovery of replacement quartic charts on the G7 pole.

This does not lift a finite-field upper rank to characteristic zero.
"""
import json,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_G7_quartic_chart';spec,data=sources(scratch/'raw')
    r=archive('research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz');priority=r['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    LM=[max((tuple(m)for m,s in f),key=key)for f in r['generators']];records=[]
    for curve,k,t in [(15,295,291),(38,542,257)]:
        p=Point(k,t,1009);P=1009;G=[]
        for i,f in enumerate(r['generators'][:37]):
            v={tuple(m):p.scalar(s)for m,s in f};c=v[LM[i]];assert c;ic=pow(c,-1,P);G.append({m:a*ic%P for m,a in v.items()if a})
        reducers={}
        for j,lm in enumerate(LM[:37]):
            for m in MONS[4]:
                if m not in reducers and all(a<=b for a,b in zip(lm,m)):reducers[m]=j,tuple(b-a for a,b in zip(lm,m))
        standard=sorted((m for m in MONS[4]if m not in reducers),key=key,reverse=True);assert len(standard)==66
        def reduce(f):
            while True:
                reducible=[m for m in f if m in reducers]
                if not reducible:return f
                m=max(reducible,key=key);a=f.pop(m);j,shift=reducers[m]
                for mm,c in G[j].items():
                    if mm==LM[j]:continue
                    at=tuple(x+y for x,y in zip(mm,shift));v=(f.get(at,0)-a*c)%P
                    if v:f[at]=v
                    else:f.pop(at,None)
        pairs=[];tails=[]
        for i in range(37):
            for j in range(i):
                lc=tuple(max(a,b)for a,b in zip(LM[i],LM[j]))
                if sum(lc)!=4 or not any(min(a,b)for a,b in zip(LM[i],LM[j])):continue
                f={}
                for h,sign in [(i,1),(j,-1)]:
                    shift=tuple(a-b for a,b in zip(lc,LM[h]))
                    for m,c in G[h].items():
                        at=tuple(a+b for a,b in zip(m,shift));v=(f.get(at,0)+sign*c)%P
                        if v:f[at]=v
                        else:f.pop(at,None)
                tail=reduce(f);pairs.append([i,j]);tails.append([tail.get(m,0)for m in standard])
        T=nmod_mat(tails,P);R,rank=T.transpose().rref();ix=[next(j for j in range(T.nrows())if R[i,j])for i in range(rank)]
        old=[pairs.index(list(pair))for pair in [(34,21),(35,22),(36,23),(34,15)]]
        raw=matrix_at(data,k,t,P,717);S=nmod_mat([[raw[i,j]for j in range(708)]for i in range(495)],P);Q=nmod_mat([[raw[i,j]for j in range(675)]for i in range(495)],P)
        coeff=[p.scalar(s)for s in spec['A0']['linear_coefficients']];target=[sum(int(raw[i,708+j])*coeff[j]for j in range(9))%P for i in range(495)]
        aug=nmod_mat([row+[target[i]]for i,row in enumerate(S.tolist())],P)
        rec={'original_curve':curve,'reflected_point':[k,t],'prime':P,'all_pairs':len(pairs),'first37_standard_quartics':66,
             'all_S_tail_rank':rank,'selected_pairs':[pairs[i]for i in ix],
             'old_four_tail_rank':nmod_mat([tails[i]for i in old],P).rank(),
             'raw_Q4_rank':Q.rank(),'raw708_rank':S.rank(),'raw708_target_augmented_rank':aug.rank()}
        records.append(rec);print('G7_QUARTIC_DISCOVERY_ONLY',rec,flush=True)
    result={'status':'FINITE_FIELD_CHART_DISCOVERY_ONLY_NOT_CHAR0_RANK_OR_MEMBERSHIP','records':records,'seconds':time.monotonic()-start}
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':run()
