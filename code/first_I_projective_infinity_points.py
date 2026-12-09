#!/usr/bin/env python3
"""Exact finite intersections with projective single-A0 roots at infinity.

The four primitive number-field factors are computed over QQ. Nonzero
regularity witnesses modulo a prime can establish units in those number
fields; all zero identities remain characteristic-zero source identities.
"""
import argparse
import json
import math
from pathlib import Path
import time

from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive,Point,a0_gates,pencil_gates,prepare,generate


def intersections(scratch):
    qc=fmpq_mpoly_ctx.get(('k','tau'));z=fmpz_poly([0,1]);one=fmpz_poly([1])
    curves=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    units=generate(scratch/'units')['S21_factors']
    def sub(s,A,B):
        f=fmpq_mpoly(s,qc);lcd=math.lcm(*(int(c.denominator) for c in f.coeffs()));dt=int(f.degrees()[1])
        return sum((int(c*lcd)*z**a*A**b*B**(dt-b) for (a,b),c in f.to_dict().items()),fmpz_poly([]))
    results=[]
    for label,A,B,root_index in [('f2_infinity',one+2*z-3*z*z,z,1),('f3_infinity',8+4*z,one+z,2)]:
        support=one
        for s in units:support*=sub(s,A,B)
        support*=one+z+z*z
        for curve,s in zip([15,38],curves):
            raw=sub(s,A,B);remaining=raw
            while remaining.degree()>0:
                g=remaining.gcd(support)
                if g.degree()<1:break
                remaining//=g
            remaining//=remaining.content()
            constant,factors=remaining.factor();factors=list(factors)
            reconstructed=fmpz_poly([int(constant)])
            for g,e in factors:reconstructed*=g**e
            assert reconstructed==remaining and all(e==1 for g,e in factors)
            results.append({'projective_root':label,'root_index':root_index,'curve':curve,
                            'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
                            'raw_polynomial':list(map(int,raw.coeffs())),
                            'remaining_polynomial':list(map(int,remaining.coeffs())),
                            'factors':[{'polynomial':list(map(int,g.coeffs())),'degree':g.degree()} for g,e in factors]})
    return results


def marker_multiples():
    pc=fmpq_mpoly_ctx.get(('k','tau'));out=[]
    literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    for r in literal['records']:
        n=r['kernel_dimension'];wc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(n))+('k','tau'))
        M=fmpq_mpoly(r['normalized_m1'],wc)
        def groups(f):
            d={}
            for e,c in f.to_dict().items():d.setdefault(e[:n],{})[e[n:]]=c
            return {m:pc.from_dict(v) for m,v in d.items()}
        mm=groups(M);m=next(iter(mm));record=[]
        for j in (0,1):
            X=fmpq_mpoly(r['kernel_images'][j],wc);xx=groups(X)
            factor,rem=divmod(xx.get(m,pc.constant(0)),mm[m]);assert not rem
            embed=wc.from_dict({(0,)*n+e:c for e,c in factor.to_dict().items()})
            assert X==embed*M,('projective marker multiple identity',j)
            record.append(str(factor))
        out.append({'m0_multiplier':record[0],'m1_multiplier':record[1],
                    'consequence':'normalized_m1=0 forces both actual markers=0, including an infinite ratio root.'})
    return out


def run(scratch,fixed_witnesses=None):
    started=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    finite=intersections(scratch)
    spec=prepare(scratch/'source')
    model=json.loads((scratch/'source/work/5889_double_surface_conditional_model.json').read_text())
    candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive'])
    witness=archive(spec['archive_sources'][5]['archive'])
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    units=generate(scratch/'source_units')['S21_factors']
    primes=[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091,1093,1097]
    reports=[]
    for record in finite:
        A=fmpz_poly(record['tau_numerator']);B=fmpz_poly(record['tau_denominator'])
        for factor in record['factors']:
            good=None;failures=[]
            fixed=next((x['regularity_witness'] for x in fixed_witnesses
                        if x['projective_root']==record['projective_root'] and x['curve']==record['curve']
                        and x['factor']['polynomial']==factor['polynomial']),None) if fixed_witnesses else None
            selected_primes=[fixed['prime']] if fixed else primes
            for prime in selected_primes:
                if time.monotonic()-started>300:raise TimeoutError('finite projective-witness search cap')
                g=nmod_poly(factor['polynomial'],prime)
                if g.degree()<1:continue
                roots=[fixed['original_point'][0]] if fixed else []
                if fixed:assert int(g(roots[0]))==0
                else:
                    for h,e in g.factor()[1]:
                        if h.degree()==1:roots.append(-int(h[0])*pow(int(h[1]),-1,prime)%prime)
                for k in roots:
                    if not k or int(B(k))%prime==0:continue
                    tau=int(A(k))%prime*pow(int(B(k))%prime,-1,prime)%prime
                    if fixed:assert [k,tau]==fixed['original_point']
                    point=Point(pow(k,-1,prime),tau,prime)
                    try:
                        for s in units:
                            point.nonzero(s,'reflected_S21');Point(k,tau,prime).nonzero(s,'original_S21')
                        gate_a=a0_gates(point,model,candidate,literal,witness)
                        gate_b=pencil_gates(point,eight,geom,exceptions,projective=True)
                        assert gate_b['rational_exception_roots'][record['root_index']] is None
                    except (AssertionError,ZeroDivisionError,ValueError) as error:
                        failures.append({'prime':prime,'k':k,'reason':str(error)[:220]});continue
                    good={'prime':prime,'original_point':[k,tau],'reflected_point':[point.k,tau],
                          'A0_regularity':gate_a,'projective_single_flag':gate_b};break
                if good:break
            result={**record,'factor':factor,'regularity_witness':good,'failed_witnesses':failures}
            reports.append(result)
            print('PROJECTIVE_FINITE_FIELD',record['projective_root'],record['curve'],factor['degree'],
                  'WITNESS',good['prime'] if good else None,'failures',len(failures),
                  'seconds',time.monotonic()-started,flush=True)
    report={'status':'FINITE_PROJECTIVE_INTERSECTIONS_AND_REGULARITY_WITNESSES',
            'marker_multiples':marker_multiples(),'records':reports,
            'all_have_regular_witness':all(r['regularity_witness'] for r in reports),
            'total_closed_coefficient_pairs':sum(r['factor']['degree'] for r in reports if r['regularity_witness']),
            'seconds':time.monotonic()-started,
            'limits':['AS conclusion requires the projective version of the proof, not finite-field ranks alone.',
                      'Removed cyclotomic points are covered by the existing all-closed theorem; S21-excluded points are outside this task.']}
    (scratch/'projective_points.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PROJECTIVE_CLOSED_REGULARITY_RESULT',report['all_have_regular_witness'],report['total_closed_coefficient_pairs'],report['seconds'],flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_projective_infinity_points')
    args=ap.parse_args();run(args.scratch.resolve())
