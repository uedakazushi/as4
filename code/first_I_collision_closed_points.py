#!/usr/bin/env python3
"""Exact number-field intersections and collision13 regularity witnesses."""
import json,time,math
from pathlib import Path
from flint import fmpz_poly,nmod_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point,a0_gates,pencil_gates,prepare,generate

def intersections(scratch):
    qc=fmpq_mpoly_ctx.get(('k','tau'));z=fmpz_poly([0,1]);one=fmpz_poly([1])
    curves=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    units=generate(scratch/'units')['S21_factors']
    def sub(s,A,B):
        f=fmpq_mpoly(s,qc);lcd=math.lcm(*(int(c.denominator)for c in f.coeffs()));D=int(f.degrees()[1])
        return sum((int(c*lcd)*z**a*A**b*B**(D-b)for (a,b),c in f.to_dict().items()),fmpz_poly([]))
    records=[]
    for label,A,B in [('collision12',z-one,one),('collision13',2*z*(z-one),z+one)]:
        support=one
        for u in units:support*=sub(u,A,B)
        support*=one+z+z*z
        for curve,s in zip([15,38],curves):
            raw=sub(s,A,B);rem=raw
            while rem.degree()>0:
                g=rem.gcd(support)
                if g.degree()<1:break
                rem//=g
            rem//=rem.content();c,ff=rem.factor();ff=list(ff);assert all(e==1 for g,e in ff)
            assert fmpz_poly([int(c)])*math.prod((g**e for g,e in ff),start=fmpz_poly([1]))==rem
            records.append({'collision':label,'curve':curve,'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'raw_polynomial':list(map(int,raw.coeffs())),'remaining_polynomial':list(map(int,rem.coeffs())),'factors':[{'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'multiplicity':e}for g,e in ff]})
    assert records==archive('research_inputs/first_I_collision_intersections.json')
    return records

def run(scratch,collision,fixed=None,rational_A0=None,kind='13'):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    records=intersections(scratch/'intersection')
    spec=prepare(scratch/'source');model=archive(str((scratch/'source/work/5889_double_surface_conditional_model.json').relative_to(ROOT)))
    candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive'])
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    units=generate(scratch/'units')['S21_factors'];reports=[]
    for record in records:
        if record['collision']!='collision'+kind:continue
        A=fmpz_poly(record['tau_numerator']);B=fmpz_poly(record['tau_denominator'])
        for factor in record['factors']:
            good=None;failures=[];fw=next((r['regularity_witness']for r in fixed if r['curve']==record['curve']and r['factor']==factor),None)if fixed else None
            primes=[fw['prime']]if fw else [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091,1093,1097]
            for p in primes:
                if time.monotonic()-start>240:raise TimeoutError('collision closed-point search cap')
                g=nmod_poly(factor['polynomial'],p);roots=[fw['original_point'][0]]if fw else [-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in g.factor()[1]if h.degree()==1]
                for a in roots:
                    assert int(g(a))==0
                    if not a or not int(B(a))%p:continue
                    tau=int(A(a))%p*pow(int(B(a))%p,-1,p)%p;pt=Point(pow(a,-1,p),tau,p)
                    try:
                        for u in units:pt.nonzero(u,'reflected_S21');Point(a,tau,p).nonzero(u,'original_S21')
                        if factor['polynomial']==[1,3]:
                            assert rational_A0 and rational_A0['point']==['-3','4/3']
                            assert (3*pt.k+9)%p==0 and (3*tau-4)%p==0
                            ag={'direct_exact_original_PA0_identity_all495_rows':True,'global_G41_chart_not_required':True}
                        else:ag=a0_gates(pt,model,candidate,literal,witness)
                        pg=pencil_gates(pt,eight,geom,exceptions,projective=True,collision={**collision,'root_indices':[0,int(kind[1])-1]})
                    except (AssertionError,ValueError,ZeroDivisionError)as error:
                        failures.append({'prime':p,'k':a,'reason':str(error)[:160]});continue
                    good={'prime':p,'original_point':[a,tau],'reflected_point':[pt.k,tau],'A0_regularity':ag,'collision_pencil':pg};break
                if good:break
            reports.append({**record,'factor':factor,'regularity_witness':good,'failed_witnesses':failures})
            print('COLLISION'+kind+'_FIELD',record['curve'],factor['degree'],'good',bool(good),'failures',len(failures),flush=True)
    result={'records':reports,'all_regular':all(r['regularity_witness']for r in reports),'total_closed_pairs':sum(r['factor']['degree']for r in reports if r['regularity_witness'])}
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');return result

if __name__=='__main__':
    collision=archive('work/first_I_collision_marker/report.json');print(run(ROOT/'work/first_I_collision_closed_points',collision)['all_regular'])
