#!/usr/bin/env python3
"""Exact quadratic norm elimination and all126 collision23 coefficient pairs."""
import argparse,hashlib,json,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly_ctx
from sympy import isprime
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_collision23_closed_points import run
from replay_first_I_single_flag_exceptions import replay

CERTIFICATE=ROOT/'certificates/first_I_collision23_closed_points.json'
def compute(scratch,expected=None):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    ff=run(scratch/'fields',expected['finite_fields']['records']if expected else None);assert ff['all_regular']and ff['total_closed_pairs']==126
    old=replay(scratch/'char0');old.pop('seconds');points=[];polys=[];checks=[];x=fmpz_poly([0,1]);one=fmpz_poly([1])
    pc=fmpz_mpoly_ctx.get(('k','tau'));kk,tt=pc.gens()
    delta=(kk+1)*(kk*kk-kk*tt+2*kk-3)*(8*kk-2)-kk*((kk+1)*tt-8*kk-4)*(-kk*kk+3*kk*tt+1)
    reflected=pc.from_dict({(4-e[0],e[1]):v for e,v in delta.to_dict().items()})
    assert reflected==-3*kk*(kk+1)*tt*tt+(kk**3+5*kk*kk+17*kk+1)*tt+6*kk*(kk-1)*(kk-3)*(kk+1)
    for r in ff['records']:
        g=fmpz_poly(r['factor']['polynomial']);cc,fs=g.factor();fs=list(fs);assert int(cc)==1 and len(fs)==1 and fs[0]==(g,1)
        assert g.gcd(g.derivative()).degree()==0 and all(g.gcd(h).degree()==0 for h in polys);polys.append(g)
        a,b,c=map(fmpz_poly,(r['a'],r['b'],r['c']));r0,r1=map(fmpz_poly,r['F_theta_remainder']);A=fmpz_poly(r['tau_numerator']);B=fmpz_poly(r['tau_denominator'])
        assert A==-r0 and B==a*r1 and g.gcd(B).degree()==0
        assert not fmpz_poly(r['norm'])%g
        assert not (a*A*A+b*A*B+c*B*B)%g
        assert not r0*B+r1*a*A
        assert (a*(A+1)**2+b*(A+1)*B+c*B*B)%g
        assert g.gcd(A-(x-one)*B).degree()==0
        assert g.gcd((x+one)*A-2*x*(x-one)*B).degree()==0
        # Only0,+/-1 fibers were removed from the exact full norm factorization.
        assert all(f['polynomial']in [[0,1],[-1,1],[1,1]]for f in r['removed_norm_factors'])
        w=r['regularity_witness'];assert isprime(w['prime'])and int(g(w['original_point'][0]))%w['prime']==0
        p=Point(*w['reflected_point'],w['prime']);points.append(p)
        for fi in [0,2]:
            for q in old['records'][fi]['used_quadric_contents']:p.nonzero(q['parameter_content'],'unmerged_f1_or_full_f3_content')
        checks.append({'curve':r['curve'],'degree':g.degree(),'primitive_irreducible_squarefree':True,'unique_tau_over_each_kappa':True,'exact_collision23_and_F_remainder':True,'collision12_or13_absent':True,'changed_tau_negative':'REJECTED'})
    for prev in archive('research_inputs/first_I_collision_intersections.json'):
        for fac in prev['factors']:assert all(g.gcd(fmpz_poly(fac['polynomial'])).degree()==0 for g in polys)
    model=json.loads((scratch/'fields/source/work/5889_double_surface_conditional_model.json').read_text());rows=json.loads((scratch/'fields/source/work/5900_conditional_parameter_module.json').read_text())['targets'];eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    coord=coordinate_identities(model,rows,eight,geom,points)
    pinpaths=['research_inputs/first_I_collision23_intersections.json','certificates/first_I_reflected_curve_exclusion.json','certificates/first_I_projective_closed_points.json','research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz']
    result={'status':'ALL126_CLOSED_COLLISION23_F15_F38_COEFFICIENT_PAIRS_NON_AS','finite_fields':ff,'number_field_checks':checks,'fresh_char0_all65_positive_rows':old,'original_coordinates_and_G6':coord,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pinpaths},'disjoint_from_other_two_collision_fields':True,'all_labelled_roots_both_Nakayama_signs':True,'limits':['126 counts coefficient pairs, not isomorphism classes.','All three pairwise ratio collisions now handled; other finite closed residuals remain.','No full AS4 classification or global Q2/Q3 rank is claimed.']}
    (scratch/'verification_report.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_ALL126_CLOSED_COLLISION23_COEFFICIENT_PAIRS_NON_AS',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_collision23_verify');ap.add_argument('--write-certificate',action='store_true');a=ap.parse_args();old=None if a.write_certificate else json.loads(CERTIFICATE.read_text());result=compute(a.scratch.resolve(),old)
    if a.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==old,'collision23 certificate mismatch'
