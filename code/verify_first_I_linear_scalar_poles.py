#!/usr/bin/env python3
"""Fresh raw-source identities after a rational tau specialization and reflection.

Discovery B-clears are undone in the number field. Verification instead
evaluates the ORIGINAL binary coefficients using tau=A/B directly.
"""
import argparse,gzip,hashlib,json,math,time
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities,a0_gates
from first_I_field_source_replay import data as field_data
from first_I_projective_infinity_points import marker_multiples
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay

def parameters(pole):
    x=fmpz_poly([0,1])
    return {'L2':(2*(x+1),x),'L8':(8*x,x+1),'Q2':(6*x*x+4*x+2,x*(x+2))}[pole]

def intersection(pole,curve,scratch):
    A,B=parameters(pole);qc=fmpq_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);one=fmpz_poly([1]);zero=fmpz_poly([])
    def sub(text):
        f=fmpq_mpoly(text,qc);Dk,Dt=map(int,f.degrees());lcd=math.lcm(*(int(c.denominator)for c in f.coeffs()))
        return sum((int(c*lcd)*x**(Dk-a)*A**b*B**(Dt-b)for (a,b),c in f.to_dict().items()),zero)
    unit=generate(scratch/'units')['S21_factors'];support=x*B*(x*x+x+one)
    for s in unit:support*=sub(s)
    text=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1]
    raw=sub(text);rem=raw
    while rem.degree()>0:
        g=rem.gcd(support)
        if g.degree()<1:break
        rem//=g
    rem//=rem.content();cc,fs=rem.factor();fs=list(fs);assert all(e==1 for g,e in fs)
    assert fmpz_poly([int(cc)])*math.prod((g**e for g,e in fs),start=one)==rem
    stored=next(r for r in archive('research_inputs/first_I_linear_scalar_pole_intersections.json')if r['pole']==pole and r['original_curve']==curve)
    assert list(map(int,raw.coeffs()))==stored['raw']and list(map(int,rem.coeffs()))==stored['remaining']
    assert [[list(map(int,g.coeffs())),int(e)]for g,e in fs]==[[f['polynomial'],f['multiplicity']]for f in stored['factors']]
    return stored,A,B

def convert_native(path):
    inp=json.loads((path/'input.json').read_text());status=json.loads((path/'native/native_status.json').read_text());assert status['status']=='EXACT_ORIGINAL_FIELD_ALL_ROWS'and status['rows']==495
    g=fmpz_poly(inp['field_polynomial']);G=fmpq_poly(g)/g.leading_coefficient();d=g.degree();B=fmpq_poly(inp['substitution']['tau_denominator']);gg,ib,t=B.xgcd(G);assert gg.degree()==0;ib/=gg[0]
    dt=inp['substitution']['target_B_clear_degree'];clears=inp['substitution']['source_B_clear_degrees'];scale={};ys=[];lines=(path/'native/coordinates.tsv').read_text().splitlines();assert len(lines)==len(inp['selected_sources'])*d
    contents=inp['substitution'].get('source_unit_contents');ct=fmpq_poly(inp['substitution'].get('target_unit_content',[1]));inverse_contents={}
    for h,c in enumerate(inp['selected_sources']):
        coeff=[]
        for j in range(d):
            ix,v=lines[h*d+j].split('\t');assert int(ix)==h*d+j;coeff.append(fmpq(v))
        e=clears[c]-dt
        if e not in scale:scale[e]=((B**e)if e>=0 else(ib**(-e)))%G
        y=(fmpq_poly(coeff)*scale[e])%G
        if contents:
            key=tuple(contents[c])
            if key not in inverse_contents:
                gc,inv,t=fmpq_poly(contents[c]).xgcd(G);assert gc.degree()==0;inverse_contents[key]=inv/gc[0]
            y=(y*ct*inverse_contents[key])%G
        ys.append(list(map(str,y.coeffs())))
    return {'status':'ORIGINAL_RAW_FIELD_PA0_CANDIDATE_FROM_EXACT_INTEGER_REPLAY','pole':inp['pole'],'original_curve':inp['original_curve'],'field_polynomial':inp['field_polynomial'],'selected_sources':inp['selected_sources'],'weights':ys,'prime':inp['prime'],'factor_degrees':inp['factor_degrees'],'digits':status['digits'],'integer_bound_bits':inp['integer_residual_bound_bits'],'B_clears_removed_in_field':True}

def compute(scratch,identity,pole,curve):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);stored,A,B=intersection(pole,curve,scratch/'intersection');factor=next(f for f in stored['factors']if f['degree']>1)
    g=fmpz_poly(factor['polynomial']);cc,fs=g.factor();assert int(cc)==1 and list(fs)==[(g,1)]and g.gcd(g.derivative()).degree()==0
    assert identity['pole']==pole and identity['original_curve']==curve and identity['field_polynomial']==factor['polynomial']
    S,T,spec,tau=field_data(scratch/'raw_original',g,A,B);G=fmpq_poly(g)/g.leading_coefficient();zero=fmpq_poly([]);ids=identity['selected_sources'];ys=[fmpq_poly([fmpq(v)for v in row])for row in identity['weights']];assert len(ids)==len(ys)
    assert any(T.values())
    for i in range(495):assert sum((S[c].get(i,zero)*y for c,y in zip(ids,ys)),zero)%G==T.get(i,zero),('fresh RAW original field row',i)
    at=next(i for i in range(495)if S[ids[0]].get(i,zero));assert (sum((S[c].get(at,zero)*y for c,y in zip(ids,ys)),zero)+S[ids[0]][at])%G!=T.get(at,zero)
    assert (sum((S[c].get(0,zero)*y for c,y in zip(ids,ys)),zero)+1)%G!=T.get(0,zero)
    # Independent original curve substitution uses inverse k, no B clear.
    k=fmpq_poly([0,1]);gg,ik,q=k.xgcd(G);assert gg.degree()==0;ik/=gg[0]
    qc=fmpq_mpoly_ctx.get(('k','tau'));F=fmpq_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],qc)
    ki_powers={a:(ik**a)%G for a,b in F.to_dict()};tau_powers={b:(tau**b)%G for a,b in F.to_dict()}
    assert not sum((c*ki_powers[a]*tau_powers[b]for(a,b),c in F.to_dict().items()),zero)%G
    if pole=='L2':assert not (tau-2*(ik+1))%G
    w=factor['single_A0_regularity_witness'];p=Point(*w['reflected_point'],w['prime']);assert int(g(p.k))%p.p==0
    units=generate(scratch/'units')['S21_factors'];original=Point(pow(p.k,-1,p.p),p.tau,p.p)
    for u in units:p.nonzero(u,'reflected_S21');original.nonzero(u,'original_S21')
    base=scratch/'raw_original/source/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());sr=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
    for u in model['parameter_contents']+sr['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'original_normalization_content')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');gate=pencil_gates(p,eight,geom,exc,projective=True)
    old=replay(scratch/'old_char0');old.pop('seconds')
    for r in old['records']:
        for q in r['used_quadric_contents']:p.nonzero(q['parameter_content'],'primitive_Q_content')
    rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,[p])
    try:a0_gates(p,model,archive(spec['archive_sources'][4]['archive']),archive(spec['archive_sources'][7]['archive']),archive(spec['archive_sources'][5]['archive']))
    except AssertionError:pass
    else:raise AssertionError('old scalar-pole chart did not reject the intended boundary')
    linear=[f for f in stored['factors']if f['degree']==1]
    if linear:
        assert pole=='L2'and curve==15 and len(linear)==1 and linear[0]['polynomial']==[3,1]
        assert A(-3)*3==4*B(-3)
    pinpaths=['research_inputs/first_I_linear_scalar_pole_intersections.json','certificates/first_I_reflected_curve_exclusion.json','certificates/first_I_projective_closed_points.json','certificates/first_I_collision13_closed_points.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json']
    result={'status':'ALL'+str(g.degree())+'_'+pole+'_F'+str(curve)+'_CLOSED_COEFFICIENT_PAIRS_NON_AS','raw_original_field_identity':identity,'fresh_RAW_all495_field_rows':True,'number_field':{'degree':g.degree(),'primitive_irreducible_squarefree':True,'tau_denominator_unit':g.gcd(B).degree()==0,'whole_intersection_input_recomputed':True,'known_rational_collision13_point':bool(linear)},'witness':{'prime':p.p,'reflected_point':[p.k,p.tau],'original_point':[original.k,original.tau],'single_A0_pencil':gate},'fresh_old_all65_char0_rows':old,'marker_multiples':marker_multiples(),'fresh_original_coordinates_and_G6':coord,'actual_weight_change_negative':'REJECTED','actual_target_plus_one_negative':'REJECTED','old_pole_chart_negative':'REJECTED','pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pinpaths},'all_labelled_roots_both_Nakayama_signs':True,'limits':['Counts coefficient pairs, not isomorphism classes.','Other scalar-pole closed residuals and full AS4 coverage remain unresolved.']}
    assert result['number_field']['tau_denominator_unit'];(scratch/'verification_report.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_RAW_ALL495_'+pole+'_F'+str(curve)+'_DEGREE'+str(g.degree())+'_NON_AS',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['L2','L8','Q2'],default='L2');ap.add_argument('--curve',type=int,choices=[15,38],default=15);ap.add_argument('--from-native',type=Path);a=ap.parse_args();certificate=ROOT/('certificates/first_I_'+a.pole+'_F'+str(a.curve)+'_closed_points.json.gz');expected=None if a.from_native else archive(str(certificate.relative_to(ROOT)))
    identity=convert_native(a.from_native)if a.from_native else expected['raw_original_field_identity'];result=compute(ROOT/('work/first_I_'+a.pole+'_F'+str(a.curve)+'_verify'),identity,a.pole,a.curve)
    if a.from_native:certificate.write_bytes(gzip.compress((json.dumps(result,indent=2)+'\n').encode(),mtime=0))
    else:assert result==expected,'raw linear-pole certificate mismatch'
