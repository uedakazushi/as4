#!/usr/bin/env python3
"""Quadratic norm intersections for collision23, with original coefficient roots."""
import json,math,time
from pathlib import Path
from flint import fmpz_poly,nmod_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point,a0_gates,pencil_gates,prepare,generate

def intersections(scratch):
    x=fmpz_poly([0,1]);one=fmpz_poly([1]);zero=fmpz_poly([])
    a=-3*x*(x+1);b=x**3+5*x*x+17*x+1;c=6*x*(x-1)*(x-3)*(x+1);h=a*c
    ctx=fmpq_mpoly_ctx.get(('k','tau'));curves=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    def mul(v,w):return(v[0]*w[0]-h*v[1]*w[1],v[0]*w[1]+v[1]*w[0]-b*v[1]*w[1])
    powers=[(one,zero)]
    for i in range(1,20):powers.append(mul(powers[-1],(zero,one)))
    def sub(s):
        f=fmpq_mpoly(s,ctx);D=int(f.degrees()[1]);lcd=math.lcm(*(int(v.denominator)for v in f.coeffs()));r=[zero,zero]
        for (i,j),v in f.to_dict().items():
            for t in range(2):r[t]+=int(v*lcd)*x**i*a**(D-j)*powers[j][t]
        return r,D
    records=[]
    for curve,s in zip([15,38],curves):
        r,D=sub(s);N=r[0]**2-b*r[0]*r[1]+h*r[1]**2
        cc,fs=N.factor();fs=list(fs);assert fmpz_poly([int(cc)])*math.prod((g**e for g,e in fs),start=one)==N
        removed=[];kept=[];rem=one
        for g,e in fs:
            if g in [x,x-one,x+one]:removed.append({'polynomial':list(map(int,g.coeffs())),'multiplicity':e,'reason':'kappa=0,+1,-1 outside S21'})
            else:
                assert e==1;kept.append({'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'multiplicity':e,'r1_gcd_degree':g.gcd(r[1]).degree()});rem*=g
        assert len(kept)==1 and kept[0]['r1_gcd_degree']==0
        records.append({'curve':curve,'a':list(map(int,a.coeffs())),'b':list(map(int,b.coeffs())),'c':list(map(int,c.coeffs())),'F_tau_clear':D,'F_theta_remainder':[list(map(int,p.coeffs()))for p in r],'norm':list(map(int,N.coeffs())),'remaining_norm':list(map(int,rem.coeffs())),'factors':kept,'removed_norm_factors':removed})
    return records

def run(scratch,fixed=None):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);records=intersections(scratch/'intersections')
    assert records==archive('research_inputs/first_I_collision23_intersections.json')
    spec=prepare(scratch/'source');model=json.loads((scratch/'source/work/5889_double_surface_conditional_model.json').read_text());candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive'])
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');units=generate(scratch/'units')['S21_factors'];out=[]
    for rec in records:
        a=fmpz_poly(rec['a']);r0,r1=map(fmpz_poly,rec['F_theta_remainder']);A=-r0;B=a*r1
        for fac in rec['factors']:
            fw=next((r['regularity_witness']for r in fixed if r['curve']==rec['curve']),None)if fixed else None
            good=None;failures=[]
            for p in ([fw['prime']]if fw else [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091,1093,1097]):
                if time.monotonic()-start>240:raise TimeoutError('collision23 finite search cap')
                g=nmod_poly(fac['polynomial'],p);roots=[fw['original_point'][0]]if fw else [-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in g.factor()[1]if h.degree()==1]
                for x in roots:
                    assert int(g(x))==0
                    if not x or not int(B(x))%p:continue
                    tau=int(A(x))%p*pow(int(B(x))%p,-1,p)%p;pt=Point(pow(x,-1,p),tau,p)
                    try:
                        for u in units:pt.nonzero(u,'reflected_S21');Point(x,tau,p).nonzero(u,'original_S21')
                        ag=a0_gates(pt,model,candidate,literal,witness)
                        pg=pencil_gates(pt,eight,geom,exceptions,projective=True,collision={'root_indices':[1,2],'skip_only':True})
                    except (AssertionError,ValueError,ZeroDivisionError)as error:
                        failures.append({'prime':p,'k':x,'reason':str(error)[:160]});continue
                    good={'prime':p,'original_point':[x,tau],'reflected_point':[pt.k,tau],'A0_regularity':ag,'collision_pencil':pg};break
                if good:break
            out.append({**rec,'factor':fac,'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'regularity_witness':good,'failed_witnesses':failures})
            print('COLLISION23_FIELD',rec['curve'],fac['degree'],'good',bool(good),'failures',len(failures),flush=True)
    result={'records':out,'all_regular':all(r['regularity_witness']for r in out),'total_closed_pairs':sum(r['factor']['degree']for r in out if r['regularity_witness'])};(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');return result

if __name__=='__main__':print(run(ROOT/'work/first_I_collision23_closed_points')['all_regular'])
