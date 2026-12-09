#!/usr/bin/env python3
"""Fresh original495 NF coefficient identities and F15/tau24 AS exclusion.

Creation requires a successful finite_linear discovery record. A timeout
or numeric rank observation cannot be used in place of that record.
"""
import argparse,gzip,hashlib,json,time
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tau24_A0_probe import source_data
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities,a0_gates
from first_I_projective_infinity_points import marker_multiples
from replay_first_I_single_flag_exceptions import replay
from first_I_unit_lift_probe import generate

CERTIFICATE=ROOT/'certificates/first_I_tau24_F15_closed_points.json.gz'
def compute(scratch,identity,curve=15):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);sources,target,spec=source_data(scratch/'original')
    assert identity['status']=='EXACT_ORIGINAL_PA0_ALL495_IN_DEGREE'+str(curve)+'_TAU24_FIELD'
    g=fmpz_poly(identity['field_polynomial']);cc,fs=g.factor();assert int(cc)==1 and list(fs)==[(g,1)]and g.degree()==curve
    G=fmpq_poly(g)/g.leading_coefficient();zero=fmpq_poly([])
    ids=identity['selected_sources'];ys=[fmpq_poly([fmpq(c)for c in row])%G for row in identity['weights']];assert len(ids)==len(ys)and all(0<=j<710 for j in ids)
    S=[{i:fmpq_poly(v)%G for i,v in s.items()}for s in sources];T={i:fmpq_poly(v)%G for i,v in target.items()}
    for i in range(495):assert sum((S[j].get(i,zero)*y for j,y in zip(ids,ys)),zero)%G==T.get(i,zero),('fresh original495 number-field row',i)
    changed=next(i for i in range(495)if S[ids[0]].get(i,zero));assert (sum((S[j].get(changed,zero)*y for j,y in zip(ids,ys)),zero)+S[ids[0]][changed])%G!=T.get(changed,zero)
    assert (sum((S[j].get(0,zero)*y for j,y in zip(ids,ys)),zero)+1)%G!=T.get(0,zero)
    # Identify the exact full closed intersection, not only one witness.
    pc=fmpq_mpoly_ctx.get(('k','tau'));f=fmpq_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],pc);co={}
    for (a,b),c in f.to_dict().items():assert c.denominator==1;co[a]=co.get(a,0)+int(c)*24**b
    original=fmpz_poly([co.get(i,0)for i in range(max(co)+1)]);original//=original.content();assert original==g
    assert g.gcd(g.derivative()).degree()==0
    p=Point(650,24,1009)if curve==15 else Point(516,24,1013);assert int(g(p.k))%p.p==0
    units=generate(scratch/'units')['S21_factors']
    for u in units:p.nonzero(u,'original_S21')
    base=scratch/'original/source/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());report=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
    for u in model['parameter_contents']+report['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'actual_original_Pf_Q_normalization')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    gate=pencil_gates(p,eight,geom,exceptions,projective=True);old=replay(scratch/'old_char0');old.pop('seconds')
    for rec in old['records']:
        for q in rec['used_quadric_contents']:p.nonzero(q['parameter_content'],'actual_primitive_Q_content')
    rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,[p])
    candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive'])
    try:a0_gates(p,model,candidate,literal,witness)
    except AssertionError:pass
    else:raise AssertionError('old A0 chart did not reject the intended tau24 pole')
    data={k:v for k,v in identity.items()if k!='seconds'}
    paths=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json','certificates/first_I_A0_source_diagnostic.json','certificates/first_I_projective_closed_points.json','research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz']
    result={'status':'ALL'+str(curve)+'_CLOSED_F'+str(curve)+'_TAU24_COEFFICIENT_PAIRS_NON_AS','original_A0_identity':data,'fresh_original_all495_field_rows':True,'exact_full_intersection_polynomial':list(map(int,g.coeffs())),'witness':{'prime':p.p,'original_point':[p.k,24],'single_A0_pencil':gate},'fresh_old_all65_char0_rows':old,'marker_multiples':marker_multiples(),'fresh_original_coordinates_and_G6':coord,'actual_weight_change_negative':'REJECTED','actual_target_plus_one_negative':'REJECTED','old_tau24_pole_chart_negative':'REJECTED','source_normalizations_are_units':True,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in paths},'all_labelled_roots_both_Nakayama_signs':True,'limits':['15 counts coefficient pairs, not isomorphism classes.','F38/tau24 and other closed residuals remain unresolved.','No generic-rank upper bound or full AS4 completion is asserted.']}
    if curve==38:result['limits']=['38 counts coefficient pairs, not isomorphism classes.','Other closed residuals remain unresolved.','No generic-rank upper bound or full AS4 completion is asserted.']
    (scratch/'verification_report.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_ALL'+str(curve)+'_F'+str(curve)+'_TAU24_CLOSED_COEFFICIENT_PAIRS_NON_AS',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--scratch',type=Path);ap.add_argument('--write-certificate',type=Path);ap.add_argument('--curve',type=int,default=15,choices=[15,38]);a=ap.parse_args()
    certificate=CERTIFICATE if a.curve==15 else ROOT/'certificates/first_I_tau24_F38_closed_points.json.gz'
    scratch=a.scratch or ROOT/('work/first_I_tau24_F'+str(a.curve)+'_verify')
    expected=None if a.write_certificate else archive(str(certificate.relative_to(ROOT)))
    raw=json.loads(a.write_certificate.read_text())if a.write_certificate else expected['original_A0_identity'];result=compute(scratch.resolve(),raw,a.curve)
    if a.write_certificate:certificate.write_bytes(gzip.compress((json.dumps(result,indent=2)+'\n').encode(),mtime=0))
    else:assert result==expected,'tau24 F15 certificate mismatch'
