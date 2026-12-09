#!/usr/bin/env python3
"""Exact polynomial cubic chart at the G24 pole.

For P=rawG15 and g=one coefficient of P, verify every component of
H*K_j=g*rawG_j-h_j*P. Cubic rank117 allows these polynomial generic
cubic members to specialize even though old monic cubic generators have poles.
"""
import collections,hashlib,json,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_degree4_rank_syzygies import MONS
from exact_parameter_fraction import RF,ZERO

def construct(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');r=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);ctx=fmpz_mpoly_ctx.get(('k','tau'));H=fmpz_mpoly(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'][8]['polynomial'],ctx);zero=ctx.constant(0)
    priority=r['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    G=[{tuple(m):fmpz_mpoly(c,ctx)for m,c in f}for f in r['generators'][:37]];LM=[max(f,key=key)for f in G];P=G[15];at=min((m for m,c in P.items()if int(c(417,454))%1013 and int(c(680,190))%1013),key=lambda m:(len(P[m]),sum(P[m].degrees()),m));g=P[at]
    U={}
    for j in range(15,37):
        u,rem=divmod(G[j][LM[j]],H);assert not rem and u%H,'cubic leading coefficient must have precisely one H factor';U[j]=u
    K={};hashes={};term_count=0;components=0
    for j in range(15,37):
        out={};h=G[j].get(at,zero)
        for m in MONS[3]:
            assert time.monotonic()-start<600,'cubic-chart600second budget';numerator=g*G[j].get(m,zero)-h*P.get(m,zero);q,rem=divmod(numerator,H);assert not rem and q*H==numerator,('cubic chart polynomial identity',j,m);components+=1
            if q:
                assert max(q.degrees())<=100 and max((abs(int(c)).bit_length()for c in q.coeffs()),default=0)<=4096,'finite cubic-polynomial gate';out[m]=q;term_count+=len(q);assert term_count<=5000000,'finite cubic total-term gate'
        K[j]=out;encoded=json.dumps([[m,str(c)]for m,c in sorted(out.items())]);hashes[str(j)]=hashlib.sha256(encoded.encode()).hexdigest();print('EXACT_G24_CUBIC_POLYNOMIAL',j,'monomials',len(out),'parameter_terms_total',term_count,'seconds',time.monotonic()-start,flush=True)
    assert not K[15]and components==22*165
    reducers={}
    for j,lm in enumerate(LM):
        for m in MONS[4]:
            if m not in reducers and all(a<=b for a,b in zip(lm,m)):reducers[m]=j,tuple(b-a for a,b in zip(lm,m))
    groups=collections.defaultdict(list)
    for m,(j,shift)in reducers.items():
        if j>=15:groups[shift.index(1)].append(j)
    assert len(reducers)==429 and all(15 in js for js in groups.values())
    pairs=[(34,21),(35,22),(36,23),(34,15)];sources=[]
    for ix,(i,j)in enumerate(pairs):
        lc=tuple(max(a,b)for a,b in zip(LM[i],LM[j]));si=tuple(a-b for a,b in zip(lc,LM[i]));sj=tuple(a-b for a,b in zip(lc,LM[j]));vi,vj=si.index(1),sj.index(1);assert vi in groups and vj in groups;sources.append((i,vi,j,vj))
        terms={(h,tuple(shift)):RF.decode(c)for h,shift,c in literal['completed_relations'][ix]['lower_generator_coefficients']}
        for h,shift,sign in [(i,si,1),(j,sj,-1)]:terms[h,shift]=terms.get((h,shift),ZERO)-sign
        for(h,shift),co in terms.items():
            if co:assert reducers.get(tuple(a+b for a,b in zip(LM[h],shift)))==(h,shift),'B minus its S source is not in selected A'
    j=16;m=next(iter(K[j]));assert H*(K[j][m]+1)!=g*G[j].get(m,zero)-G[j].get(at,zero)*P.get(m,zero),'changed cubic identity accepted'
    report={'status':'EXACT_ALL3630_PARAMETER_POLYNOMIAL_CUBIC_CHART_IDENTITIES','H':str(H),'pivot_generator':15,'pivot_monomial':list(at),'pivot_coefficient':str(g),
            'K_polynomial_sha256':hashes,'total_parameter_terms':term_count,'selected_cubic_variable_groups':{str(v):js for v,js in groups.items()},'four_S_sources':[list(s)for s in sources],
            'all_four_B_minus_S_in_selected_A':True,'actual_K_coefficient_plus_one_negative':'REJECTED',
            'proof_dependency':'Uniform cubic upper117 and generic original first37 membership are accepted written dependencies. No uniform quartic upper433 is asserted.'}
    (scratch/'cubic_chart_report.json').write_text(json.dumps(report,indent=2)+'\n');return G,LM,reducers,P,K,U,g,report

if __name__=='__main__':construct(ROOT/'work/first_I_G24_cubic_chart')
