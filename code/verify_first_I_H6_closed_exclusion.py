#!/usr/bin/env python3
"""Combine exact forbidden-marker roots with original A0 and three old kernels."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive,prepare,Point,a0_gates,pencil_gates,coordinate_identities
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay

def compute(scratch):
    start=time.monotonic();markerpath='certificates/first_I_H6_marker_rows_compact.json.gz';marker=archive(markerpath);assert marker['status']=='BOTH_H6_ADDITIONAL_RATIO_KERNELS_HAVE_M0_M1_ZERO_EXACTLY';assert marker['fresh_polynomial_source_checks']['fresh15_quotient_identities']and marker['fresh_polynomial_source_checks']['fresh6_zero_minor_identities'];cases=[r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H6'];spec=prepare(scratch/'raw');base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());source=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text());candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive']);old=replay(scratch/'old_char0');old.pop('seconds');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');units=generate(scratch/'units')['S21_factors'];points=[];records=[]
    for rec in cases:
        p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);op=Point(pow(p.k,-1,p.p),p.tau,p.p);points.append(p);m=next(r for r in marker['records']if r['curve']==rec['curve']);assert m['field_degree']==rec['field_degree']and m['witness']==rec['witness']and m['all8_marker_row_components_exact'];root=m['additional_ratio_root_mod_prime']
        for u in units:p.nonzero(u,'H6_reflected_S21');op.nonzero(u,'H6_original_S21')
        a0=a0_gates(p,model,candidate,literal,witness)
        for u in model['parameter_contents']+source['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'H6_original_normalization')
        for r in old['records']:
            for u in r['used_quadric_contents']:p.nonzero(u['parameter_content'],'H6_old_quadric_content')
        gate=pencil_gates(p,eight,geom,exceptions,projective=True,marker_root=root);assert gate['separately_certified_marker_factor']['root']==root and gate['quotient_degree_universal_bound']==2
        bad=False
        try:pencil_gates(p,eight,geom,exceptions,projective=True,marker_root=(root+1)%p.p)
        except AssertionError:bad=True
        assert bad,'changed extra ratio root not rejected'
        records.append({'curve':rec['curve'],'field_degree':rec['field_degree'],'witness':rec['witness'],'A0_original_regularity':a0,'old_three_ratio_kernels_and_deflated_quotients':gate,'additional_marker_root_excluded_by_exact_row_certificate':True,'actual_changed_marker_root_rejected':True})
        print('PASS_H6_CLOSED_NON_AS',rec['field_degree'],'seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in records)==197;rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,points);pins=[markerpath,'research_inputs/first_I_pencil_gate_intersections.json']
    return {'status':'ALL197_H6_PENCIL_GATE_CLOSED_COEFFICIENT_PAIRS_NON_AS','records':records,'fresh_old_all65_char0':old,'fresh_original_coordinates_and_G6':coord,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['Original A0 membership is regular at both fields,including all41 leads,quartic coefficients,detC,originalD,and15/117 ranks.','Fresh all15 quotient identities show the additional common ratio factor is exactly linear;the characteristic-zero Cramer row certificate puts the m1 marker in its rank5 row space,so the extra kernel cannot have m1 nonzero.','Deflating only that separately certified forbidden-marker factor leaves coprime linear quotients. The three old ratio roots retain all old positive P*m1 kernel identities and unit contents.','All other ratio values have rank6 and the universal augmented-marker minors force both markers zero. The original coordinate identities then give the fixed-G6 exclusion,in all embeddings and both signs.'],'limits':['H4 five-dimensional kernels and D4 coordinate degeneration remain open.','Inherited generic original-source and kernel proof audit statuses are retained;full AS4 is incomplete.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_H6_closed_exclusion';r=compute(scratch);path=ROOT/'certificates/first_I_H6_closed_exclusion.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed evidence';path.write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(str(path.relative_to(ROOT))),'H6 closed exclusion replay mismatch'
    (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
