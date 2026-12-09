#!/usr/bin/env python3
"""Independent original RAW replay for quadratic scalar-pole fields."""
import argparse,gzip,hashlib,json,time
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities,a0_gates
from first_I_field_source_replay import data as field_data
from first_I_projective_infinity_points import marker_multiples
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay
from first_I_quadratic_scalar_norms import intersection,parameters,original_F,WITNESSES
from fixed_certificate_archive import write_new_archive

def convert_native(path):
    inp=json.loads((path/'input.json').read_text());status=json.loads((path/'native/native_status.json').read_text())
    if status['status']=='EXACT_THETA_PRESENTATION_ALL_ROWS':return convert_theta_native(path,inp,status)
    assert status['status']=='EXACT_ORIGINAL_FIELD_ALL_ROWS'and status['rows']==495
    g=fmpz_poly(inp['field_polynomial']);G=fmpq_poly(g)/g.leading_coefficient();d=g.degree()
    lines=(path/'native/coordinates.tsv').read_text().splitlines();assert len(lines)==len(inp['selected_sources'])*d
    yy={};zero=fmpq_poly([])
    for h,c in enumerate(inp['selected_sources']):
        coeff=[]
        for j in range(d):
            ix,v=lines[h*d+j].split('\t');assert int(ix)==h*d+j;coeff.append(fmpq(v))
        # Integer sources = source_scale * ORIGINAL source. Likewise target.
        y=fmpq_poly(coeff)/fmpq(inp['target_scale'])
        if c<710:yy[c]=yy.get(c,zero)+y*fmpq(inp['source_scales'][c])
        else:
            assert inp['new_source_layout']=={'base':710,'multiples_per_quadric':45,'maps_to_original_RAW_sources':True}
            a,m=divmod(c-710,45)
            for i,v in inp['new_quadric_maps'][a].items():
                old=45*int(i)+m;yy[old]=yy.get(old,zero)+(y*fmpq_poly([fmpq(t)for t in v]))%G
    ids=sorted(c for c,y in yy.items()if y%G);ys=[list(map(str,(yy[c]%G).coeffs()))for c in ids]
    return {'status':'ORIGINAL_RAW_FIELD_PA0_CANDIDATE_FROM_EXACT_INTEGER_REPLAY','pole':inp['pole'],
        'original_curve':inp['original_curve'],'field_polynomial':inp['field_polynomial'],
        'selected_sources':ids,'weights':ys,'prime':inp['prime'],
        'factor_degrees':inp['factor_degrees'],'digits':status['digits'],
        'integer_bound_bits':inp['integer_residual_bound_bits'],'constant_column_scales_removed':True}

def convert_theta_native(path,inp,status):
    assert status['rows']==495
    g=fmpz_poly(inp['field_polynomial']);G=fmpq_poly(g)/g.leading_coefficient();d=g.degree();sub=inp['substitution']
    a=fmpq_poly(sub['a']);h,ia,t=a.xgcd(G);assert h.degree()==0;ia/=h[0];ct=fmpq_poly(sub['target_unit_content']);DT=sub['target_a_clear_degree']
    lines=(path/'native/coordinates.tsv').read_text().splitlines();assert len(lines)==len(inp['selected_sources'])*d
    ys=[];inverses={};powers={}
    for at,col in enumerate(inp['selected_sources']):
        coeff=[]
        for j in range(d):
            ix,v=lines[at*d+j].split('\t');assert int(ix)==at*d+j;coeff.append(fmpq(v))
        key=tuple(sub['source_unit_contents'][col])
        if key not in inverses:
            h,ic,t=fmpq_poly(list(key)).xgcd(G);assert h.degree()==0;inverses[key]=ic/h[0]
        e=sub['source_a_clear_degrees'][col]-DT
        if e not in powers:powers[e]=((a**e)if e>=0 else(ia**(-e)))%G
        y=(fmpq_poly(coeff)*ct*inverses[key]*powers[e])%G
        ys.append({'denominator':str(y.denom()),'numerator':list(map(str,y.numer().coeffs()))})
    return {'status':'ORIGINAL_RAW_FIELD_PA0_CANDIDATE_FROM_EXACT_THETA_INTEGER_REPLAY',
        'pole':inp['pole'],'original_curve':inp['original_curve'],'field_polynomial':inp['field_polynomial'],
        'selected_sources':inp['selected_sources'],'weights':ys,'prime':inp['prime'],'factor_degrees':inp['factor_degrees'],
        'digits':status['digits'],'integer_bound_bits':inp['integer_residual_bound_bits'],
        'all_a_clears_and_unit_contents_removed_in_field':True,
        'weight_storage':'common_integer_denominator_per_polynomial'}

def compute(scratch,identity,pole,curve):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    stored,A,B,norm_report=intersection(pole,curve)
    factor=next(f for f in stored['factors']if f['degree']>3);g=fmpz_poly(factor['polynomial']);G=fmpq_poly(g)/g.leading_coefficient()
    assert identity['pole']==pole and identity['original_curve']==curve and identity['field_polynomial']==factor['polynomial']
    S,T,spec,tau=field_data(scratch/'raw_original',g,A,B);zero=fmpq_poly([]);ids=identity['selected_sources']
    ys=[fmpq_poly([fmpq(v)for v in row['numerator']])/fmpq(row['denominator'])if isinstance(row,dict)else fmpq_poly([fmpq(v)for v in row])for row in identity['weights']];assert len(ids)==len(ys)and len(set(ids))==len(ids)
    assert all(0<=c<710 for c in ids)and any(T.values())
    for i in range(495):
        assert sum((S[c].get(i,zero)*y for c,y in zip(ids,ys)),zero)%G==T.get(i,zero),('fresh RAW original field row',i)
    at=next(i for i in range(495)if S[ids[0]].get(i,zero))
    assert (sum((S[c].get(at,zero)*y for c,y in zip(ids,ys)),zero)+S[ids[0]][at])%G!=T.get(at,zero)
    assert (sum((S[c].get(0,zero)*y for c,y in zip(ids,ys)),zero)+1)%G!=T.get(0,zero)
    k=fmpq_poly([0,1]);gg,ik,q=k.xgcd(G);assert gg.degree()==0;ik/=gg[0]
    F=original_F(curve);kp={a:(ik**a)%G for a,b in F.to_dict()};tp={b:(tau**b)%G for a,b in F.to_dict()}
    assert not sum((c*kp[a]*tp[b]for(a,b),c in F.to_dict().items()),zero)%G
    a,b,c=parameters(pole);assert not (fmpq_poly(a)*tau*tau+fmpq_poly(b)*tau+fmpq_poly(c))%G
    pp,kk,tt=WITNESSES[pole,curve];p=Point(kk,tt,pp);assert int(g(p.k))%p.p==0
    assert int(B(p.k))%p.p and (int(A(p.k))-p.tau*int(B(p.k)))%p.p==0
    original=Point(pow(p.k,-1,p.p),p.tau,p.p)
    for u in generate(scratch/'units')['S21_factors']:p.nonzero(u,'reflected_S21');original.nonzero(u,'original_S21')
    base=scratch/'raw_original/source/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());sr=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
    for u in model['parameter_contents']+sr['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'original_normalization_content')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    gate=pencil_gates(p,eight,geom,exc,projective=True);old=replay(scratch/'old_char0');old.pop('seconds')
    for r in old['records']:
        for q in r['used_quadric_contents']:p.nonzero(q['parameter_content'],'primitive_Q_content')
    rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,[p])
    try:a0_gates(p,model,archive(spec['archive_sources'][4]['archive']),archive(spec['archive_sources'][7]['archive']),archive(spec['archive_sources'][5]['archive']))
    except AssertionError:pass
    else:raise AssertionError('old scalar-pole chart did not reject the intended boundary')
    pinpaths=['research_inputs/first_I_quadratic_scalar_pole_norms.json','certificates/first_I_reflected_curve_exclusion.json',
        'certificates/first_I_projective_closed_points.json',
        'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json']
    result={'status':'ALL'+str(g.degree())+'_'+pole+'_F'+str(curve)+'_CLOSED_COEFFICIENT_PAIRS_NON_AS',
        'raw_original_field_identity':identity,'fresh_RAW_all495_field_rows':True,'number_field':norm_report,
        'witness':{'prime':p.p,'reflected_point':[p.k,p.tau],'original_point':[original.k,original.tau],'single_A0_pencil':gate},
        'fresh_old_all65_char0_rows':old,'marker_multiples':marker_multiples(),'fresh_original_coordinates_and_G6':coord,
        'actual_weight_change_negative':'REJECTED','actual_target_plus_one_negative':'REJECTED','old_pole_chart_negative':'REJECTED',
        'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pinpaths},
        'all_labelled_roots_both_Nakayama_signs':True,
        'limits':['Counts coefficient pairs, not isomorphism classes.','Other scalar-pole fields and full AS4 coverage remain unresolved.']}
    (scratch/'verification_report.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS_RAW_ALL495_'+pole+'_F'+str(curve)+'_DEGREE'+str(g.degree())+'_NON_AS',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['C1','C2'],default='C1');ap.add_argument('--curve',type=int,choices=[15,38],default=15);ap.add_argument('--from-native',type=Path);a=ap.parse_args()
    certificate=ROOT/('certificates/first_I_'+a.pole+'_F'+str(a.curve)+'_closed_points.json.gz')
    expected=None if a.from_native else archive(str(certificate.relative_to(ROOT)))
    identity=convert_native(a.from_native)if a.from_native else expected['raw_original_field_identity']
    result=compute(ROOT/('work/first_I_'+a.pole+'_F'+str(a.curve)+'_verify'),identity,a.pole,a.curve)
    if a.from_native:print('NEW_FIXED_CERTIFICATE_FILES',write_new_archive(certificate,result),flush=True)
    else:assert result==expected,'raw quadratic-pole certificate mismatch'
