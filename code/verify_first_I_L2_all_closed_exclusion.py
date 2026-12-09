#!/usr/bin/env python3
"""Close L2 and its actual generator reflection,without generic-pole gaps.

Fresh complete controls,original466 minors,intrinsic/point witnesses,and
full exact small-field positive identities. No native GB calls in replay.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_L2_closed_control_screen import control_inventory
from first_I_degree4_rank_syzygies import sources,matrix_at
from first_I_intrinsic_cubic_kernel import witness as cubic_witness
from first_I_second_root_pf_point import witness as point_witness
from first_I_three_roots_unit_frames import inputs
from first_I_uniform_cubic_rank import Units
from verify_first_I_reflected_curves_all_closed import integer,QC
from first_I_tau24_A0_probe import up
from first_I_pencil_boundary_field import Field,fresh_quotients
from first_I_closed_pencil_replay import replay_case
from replay_first_I_single_flag_exceptions import replay
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_L2_all_closed_exclusion.json.gz'
DISC='research_inputs/first_I_L2_closed_control_discovery.json.gz'
SMALL='research_inputs/first_I_L2_small_closed_positive_discovery.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second L2 all-closed verifier')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    frozen=archive(DISC);small=archive(SMALL);h6=archive('research_inputs/first_I_L2_H6_closed_positive_discovery.json.gz')
    for record in[frozen,small,h6]:
        for path,digest in record['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    A,B,text,G,basis,Stexts,controls,candidates=control_inventory()
    assert list(controls.values())==frozen['controls'],'actual positive-basis and post-A0 gates differ'
    assert set(candidates)=={tuple(r['field_polynomial'])for r in frozen['records']}
    assert len(candidates)==27 and sum(len(c)-1 for c in candidates)==198
    scratch=ROOT/'work/first_I_L2_all_closed_exclusion_verify';scratch.mkdir(exist_ok=True);spec,data=sources(scratch/'raw')
    assert spec['fresh_source_sha256']==frozen['fresh_original_source_sha256']==small['fresh_original_source_sha256']
    parent=scratch/'raw/work';model=json.loads((parent/'5889_double_surface_conditional_model.json').read_text());extra=json.loads((parent/'5894_double_surface_conditional_source_report.json').read_text());rows=json.loads((parent/'5900_conditional_parameter_module.json').read_text())['targets']
    geom,tab,fresh_quotients_report=fresh_quotients();assert fresh_quotients_report==small['fresh_quotients'];eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    old=replay(scratch/'all65');old.pop('seconds');assert old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    coord=coordinate_identities(model,rows,eight,geom,[]);S=Units(Stexts)
    scalars=model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator'],geom['coordinate_D'],'12*k*(k-1)']+[r['normalizer']for r in coord['fresh_raw_normalizers']]+coord['A1_A2_images_only_m0_m1_coefficients']+old['generic_structure']['cleared_relation_normalizers']
    prior=archive('certificates/first_I_reflected_curves_all_closed.json.gz');scalars += [r['determinant']for r in prior['fresh_coordinate_determinants']]
    normalization=[]
    for s in scalars:
        unit=S.test(integer(fmpq_mpoly(s,QC)));assert unit is not None;normalization.append({'polynomial':s,'S21_unit':unit})
    _,gates,U=inputs(scratch);reports=[];points=[];small_by_index={q['field_index']:q for q in small['records']+h6['records']};degree=0
    for index,r in enumerate(frozen['records']):
        g=fmpz_poly(r['field_polynomial']);assert g.degree()==r['degree'];c,ff=g.factor();assert len(ff)==1 and ff[0]==(g,1)
        assert all(up(text(s).num)%g for s in Stexts)and B%g
        w=r['witness'];p,k,tau=w['prime'],w['k'],w['tau'];assert int(g.leading_coefficient())%p and int(g(k))%p==0 and int(B(k))%p and(int(A(k))-tau*int(B(k)))%p==0
        pt=Point(k,tau,p);assert all(pt.scalar(s)for s in Stexts);M=matrix_at(data,k,tau,p,708);minor=w['source466_minor'];assert minor['rank']==466 and len(minor['rows'])==len(minor['columns'])==466
        delta=int(nmod_mat([[M[i,j]for j in minor['columns']]for i in minor['rows']],p).det());assert delta and delta==minor['determinant_modp']
        zero_gates=[i for i,s in enumerate(gates[3:],3)if not up(text(s).num)%g];item={'field_index':index,'degree':r['degree'],'field_polynomial':r['field_polynomial'],'point':{'prime':p,'k':k,'tau':tau},'fresh_original466_minor':minor,'critical_pencil_gates_zero_in_field':zero_gates}
        if index in small_by_index:
            F=Field(dict(r,tau_numerator=[2,2],tau_denominator=[0,1]));small_proof=replay_case(small_by_index[index],F,geom,tab,model,eight);item.update(status='ALL_EMBEDDINGS_SMALL_PENCIL_POSITIVE_SOURCE_EXCLUSION',small_pencil=small_proof)
        else:
            assert not zero_gates
            cubic=cubic_witness(pt,geom)
            if cubic['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':item.update(status='ALL_EMBEDDINGS_INTRINSIC_THREE_CUBIC_EXCLUSION',cubic=cubic)
            else:
                assert index==12 and g.degree()==6 and cubic['status']=='CUBIC_RANK_WITNESS_MISSING'and cubic['root']==1 and cubic['actual']==8
                other=cubic_witness(pt,geom,(0,2));pf=point_witness(pt,geom,model,eight);assert pf['status']=='ORIGINAL_BORDER_PF_NONZERO_AT_NECESSARY_MARKER_POINT'
                item.update(status='ALL_EMBEDDINGS_SECOND_ROOT_POSITIVE_POINT_ORIGINAL_PF_EXCLUSION',other_cubic=other,second_root=pf)
        degree+=r['degree'];reports.append(item);points.append(pt)
        print('PASS_L2_CLOSED_FIELD',index,'degree',r['degree'],item['status'],'seconds',time.monotonic()-start,flush=True)
    assert len(reports)==27 and degree==198 and set(small_by_index)=={0,5,8,11,14}
    coordinates=coordinate_identities(model,rows,eight,geom,points)
    witness=archive(spec['archive_sources'][5]['archive']);assert len(witness['cleared_Pf_numerators_for_PA0'])==33 and set(witness['original_Pf_source_indices'])==set(range(675,708))
    # Every actual Pf denominator zero must be already AS-excluded or
    # in the freshly enumerated control fields;no assumed pole is dropped.
    D=up(text(witness['common_denominator']).num);assert D
    allowed=[up(text(s).num)for s in Stexts]+[fmpz_poly([1,1,1]),up(text('tau-24').num)]+[fmpz_poly(list(q))for q in candidates]
    allowed += [up(text(s).num)for s in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]]
    for g,e in D.factor()[1]:assert any(q and not q%g for q in allowed),'actual Pf denominator outside complete support'
    pins=[DISC,SMALL,'research_inputs/first_I_L2_H6_closed_positive_discovery.json.gz','certificates/first_I_graph_quartic_upper_bound_L2.json.gz','certificates/first_I_four_support_curves_generic_exclusion.json.gz',
        'certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_tau24_all_closed_exclusion.json.gz',
        'certificates/first_I_Q2_global_uniform_rank.json.gz','certificates/first_I_Q3_reduced_open_rank.json.gz',
        'certificates/first_I_intrinsic_cubic_bound.json.gz','certificates/first_I_three_root_projective_uniform_ranks.json.gz',
        'code/first_I_closed_pencil_replay.py',spec['archive_sources'][5]['archive']]
    result={'status':'L2_AND_ACTUAL_GENERATOR_REFLECTION_ALL_S21_P_UNIT_CLOSED_CANDIDATES_NON_AS',
        'field_count':27,'coefficient_pair_count':198,'fresh_complete_positive_and_post_controls':list(controls.values()),
        'records':reports,'fresh_original_source_sha256':spec['fresh_source_sha256'],'actual_original_and_coordinate_S21_units':normalization,
        'fresh_all65_positive_rows':old,'fresh_original_pencil_quotients':fresh_quotients_report,'fresh_original_coordinates_and_G6':coordinates,
        'original_Pf_residual_recipe':{'D':witness['common_denominator'],'source_indices':witness['original_Pf_source_indices'],'numerator_input':spec['archive_sources'][5]['archive']},
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'All actual first37,new-quartic native/row/trace and original post-A0 support polynomials are freshly factored with exact multiplication back. The only identically zero old factor is L2 itself,and its only origin is the obsolete A0 gate. S21-excluded,cyclotomic,Pf-curve and already all-closed tau24 points are removed only by the accepted exact whole-curve exclusions.',
            'Outside the27 irreducible control fields,the new positive basis is regular and the global Q2/Q3 ranks identify its first37 with the original source spans. Its positive quartic change and truncated S criterion therefore give originalQ4rank433. The fixed cleared original Pf residual belongs generically to Q4 by the accepted regular433-frame argument;the new sharp graph upper bound extends its augmented433 bound to every closed graph point. Hence originalPA0 membership holds there,with unit originalPfD.',
            'At every control field,a fresh original466 minor is nonzero at a full-degree good-prime root. It is therefore nonzero in the irreducible characteristic-zero field and every embedding. The uniform graph augmented466 upper bound extends originalPA0 at all these embeddings. Actual source and coordinate normalizers are all S21 units,P invertible forcesA0.',
            'Twenty-one regular fields use intrinsic cubic9/9/16 lower minors and exact common-point/line upper bounds. The remaining regular degree6 field has second cubic rank8;two positive linear relations force a necessary marker point where an actual original Pf is nonzero. Other ratios and both-marker-zero reduce to fixedG6.',
            'The five small fields of total degree16 have complete finite/projective pencil coverage and infinity. This includes the H6 degree3 field,where the three known cubic witnesses alone do not cover its extra ratio. Actual source scalings,positive homogeneous D4 relations,all maximal-minor quotient gcds,exact RREF kernels and all stored affine positive unit identities are freshly checked over their coefficient fields,with actual rational tau. These exclude all remaining critical kernels.',
            'Thus every closed L2 point is non-AS. The already verified actual generator reflection preserves S21,the P-unit chart,and AS,and sends L2 to2k-tau+2. It gives all-closed exclusion on L2 reciprocal as well,both root labels and Nakayama signs included.'],
        'limits':['This closes two of the four formerly generic-only curves;L21,D4 finite exceptions and the reflection finite intersection remain open.','The198 pairs here are not added to the older39/7906 census without a disjointness proof.','Other charts,AS sufficiency,all isomorphisms and fullAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'L2 all-closed fresh replay mismatch'
