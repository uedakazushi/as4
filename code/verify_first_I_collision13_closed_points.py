#!/usr/bin/env python3
"""Full char0 replay and unit gates for all79 f1=f3 closed coefficient pairs."""
import argparse,hashlib,json,time
from pathlib import Path
from flint import fmpz_poly
from sympy import isprime
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_collision_marker import run as marker
from first_I_rational_A0 import run as rational
from first_I_collision_closed_points import run as fields
from replay_first_I_single_flag_exceptions import replay

CERTIFICATE=ROOT/'certificates/first_I_collision13_closed_points.json'

def compute(scratch,expected=None):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    rat=rational(scratch/'rational',expected['rational_original_A0']if expected else None)
    modelpath=scratch/'rational/source/work/5889_double_surface_conditional_model.json'
    new=marker(scratch/'marker',expected['collision_marker']if expected else None,modelpath);new.pop('seconds')
    ff=fields(scratch/'fields',new,expected['finite_fields']['records']if expected else None,rat)
    assert ff['all_regular']and ff['total_closed_pairs']==79
    old=replay(scratch/'old_char0');old.pop('seconds')
    polys=[];points=[];checks=[];z=fmpz_poly([0,1]);one=fmpz_poly([1])
    for r in ff['records']:
        g=fmpz_poly(r['factor']['polynomial']);c,fs=g.factor();fs=list(fs)
        assert len(fs)==1 and fs[0]==(g,1)and int(c)==1
        assert g.gcd(g.derivative()).degree()==0 and all(g.gcd(h).degree()==0 for h in polys);polys.append(g)
        assert not fmpz_poly(r['raw_polynomial'])%g
        A=fmpz_poly(r['tau_numerator']);B=fmpz_poly(r['tau_denominator']);assert g.gcd(B).degree()==0
        assert not (one+z)*A-2*z*(z-one)*B
        assert ((one+z)*(A+1)-2*z*(z-one)*B)%g
        # The other collision12 curve cannot pass through this S21 field.
        assert g.gcd(A-(z-one)*B).degree()==0
        w=r['regularity_witness'];assert isprime(w['prime'])and int(g(w['original_point'][0]))%w['prime']==0
        p=Point(*w['reflected_point'],w['prime']);points.append(p)
        # At collision13 only f2 retains its old three-column membership.
        for q in old['records'][1]['used_quadric_contents']:p.nonzero(q['parameter_content'],'singleton_f2_content')
        checks.append({'curve':r['curve'],'degree':g.degree(),'irreducible_squarefree':True,'exact_collision13':True,'collision12_absent':True,'changed_tau_negative':'REJECTED'})
    model=json.loads(modelpath.read_text());rows=json.loads((scratch/'rational/source/work/5900_conditional_parameter_module.json').read_text())['targets']
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    coord=coordinate_identities(model,rows,eight,geom,points)
    pinpaths=['research_inputs/first_I_collision_intersections.json','certificates/first_I_reflected_curve_exclusion.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json','research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz']
    result={'status':'ALL79_CLOSED_COLLISION13_F15_F38_COEFFICIENT_PAIRS_NON_AS','rational_original_A0':rat,'collision_marker':new,'finite_fields':ff,'number_field_checks':checks,'old_char0_singleton_membership':old,'original_coordinates_and_G6':coord,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pinpaths},'all_labelled_roots_both_Nakayama_signs':True,'limits':['79 counts coefficient pairs, not isomorphism classes.','Collision12, collision23 and other closed residuals still require proofs.','No full AS4 classification or global Q2/Q3 rank is claimed.']}
    (scratch/'verification_report.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_ALL79_CLOSED_COLLISION13_COEFFICIENT_PAIRS_NON_AS',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_collision13_verify');ap.add_argument('--write-certificate',action='store_true');a=ap.parse_args()
    old=None if a.write_certificate else json.loads(CERTIFICATE.read_text());result=compute(a.scratch.resolve(),old)
    if a.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==old,'collision13 certificate mismatch'
