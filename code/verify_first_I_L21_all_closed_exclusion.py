#!/usr/bin/env python3
"""Close L21 using the new positive second-root cubic identity.

Fresh complete controls,original466 minors,intrinsic/point witnesses,and
full exact small-field positive identities. No native GB calls in replay.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_L21_closed_control_screen import control_inventory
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
from verify_first_I_L21_second_kernel_positive_cubic import compute as positive_compute

CERT='certificates/first_I_L21_all_closed_exclusion.json.gz'
DISC='research_inputs/first_I_L21_closed_control_discovery.json.gz'
SMALL='research_inputs/first_I_L21_small_closed_positive_discovery.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second L21 all-closed verifier')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    assert positive_compute()==archive('certificates/first_I_L21_second_kernel_positive_cubic.json.gz')
    frozen=archive(DISC);small=archive(SMALL);extra_saved=archive('research_inputs/first_I_L21_regular19_closed_positive_discovery.json.gz')
    for record in[frozen,small,extra_saved]:
        for path,digest in record['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    A,B,text,G,basis,Stexts,controls,candidates=control_inventory()
    assert list(controls.values())==frozen['controls'],'actual positive-basis and post-A0 gates differ'
    assert set(candidates)=={tuple(r['field_polynomial'])for r in frozen['records']}
    assert len(candidates)==34 and sum(len(c)-1 for c in candidates)==392
    scratch=ROOT/'work/first_I_L21_all_closed_exclusion_verify';scratch.mkdir(exist_ok=True);spec,data=sources(scratch/'raw')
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
    _,gates,U=inputs(scratch);reports=[];points=[];small_by_index={q['field_index']:q for q in small['records']+extra_saved['records']};degree=0
    for index,r in enumerate(frozen['records']):
        g=fmpz_poly(r['field_polynomial']);assert g.degree()==r['degree'];c,ff=g.factor();assert len(ff)==1 and ff[0]==(g,1)
        assert all(up(text(s).num)%g for s in Stexts)and B%g
        w=r['witness'];p,k,tau=w['prime'],w['k'],w['tau'];assert int(g.leading_coefficient())%p and int(g(k))%p==0 and int(B(k))%p and(int(A(k))-tau*int(B(k)))%p==0
        pt=Point(k,tau,p);assert all(pt.scalar(s)for s in Stexts);M=matrix_at(data,k,tau,p,708);minor=w['source466_minor'];assert minor['rank']==466 and len(minor['rows'])==len(minor['columns'])==466
        delta=int(nmod_mat([[M[i,j]for j in minor['columns']]for i in minor['rows']],p).det());assert delta and delta==minor['determinant_modp']
        zero_gates=[i for i,s in enumerate(gates[3:],3)if not up(text(s).num)%g];item={'field_index':index,'degree':r['degree'],'field_polynomial':r['field_polynomial'],'point':{'prime':p,'k':k,'tau':tau},'fresh_original466_minor':minor,'critical_pencil_gates_zero_in_field':zero_gates}
        if index in small_by_index:
            F=Field(dict(r,tau_numerator=[-1,6,-1],tau_denominator=[0,1]));small_proof=replay_case(small_by_index[index],F,geom,tab,model,eight);item.update(status='ALL_EMBEDDINGS_SMALL_PENCIL_POSITIVE_SOURCE_EXCLUSION',small_pencil=small_proof)
        else:
            assert not zero_gates
            cubic=cubic_witness(pt,geom)
            if cubic['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':item.update(status='ALL_EMBEDDINGS_INTRINSIC_THREE_CUBIC_EXCLUSION',cubic=cubic)
            else:
                assert index==20 and g.degree()==10 and cubic['status']=='CUBIC_RANK_WITNESS_MISSING'and cubic['root']==1 and cubic['actual']==8
                other=cubic_witness(pt,geom,(0,2));pf=point_witness(pt,geom,model,eight);assert pf['status']=='ORIGINAL_BORDER_PF_NONZERO_AT_NECESSARY_MARKER_POINT'
                item.update(status='ALL_EMBEDDINGS_SECOND_ROOT_POSITIVE_POINT_ORIGINAL_PF_EXCLUSION',other_cubic=other,second_root=pf)
        degree+=r['degree'];reports.append(item);points.append(pt)
        print('PASS_L21_CLOSED_FIELD',index,'degree',r['degree'],item['status'],'seconds',time.monotonic()-start,flush=True)
    assert len(reports)==34 and degree==392 and set(small_by_index)=={5,7,8,9,10,17,19}
    coordinates=coordinate_identities(model,rows,eight,geom,points)
    witness=archive(spec['archive_sources'][5]['archive']);assert len(witness['cleared_Pf_numerators_for_PA0'])==33 and set(witness['original_Pf_source_indices'])==set(range(675,708))
    # Every actual Pf denominator zero must be already AS-excluded or
    # in the freshly enumerated control fields;no assumed pole is dropped.
    D=up(text(witness['common_denominator']).num);assert D
    allowed=[up(text(s).num)for s in Stexts]+[fmpz_poly([1,1,1]),up(text('tau-24').num)]+[fmpz_poly(list(q))for q in candidates]
    allowed += [up(text(s).num)for s in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]]
    for g,e in D.factor()[1]:assert any(q and not q%g for q in allowed),'actual Pf denominator outside complete support'
    pins=[DISC,SMALL,'research_inputs/first_I_L21_regular19_closed_positive_discovery.json.gz','certificates/first_I_graph_quartic_upper_bound_L21.json.gz','certificates/first_I_L21_second_kernel_positive_cubic.json.gz','certificates/first_I_L2_all_closed_exclusion.json.gz','certificates/first_I_four_support_curves_generic_exclusion.json.gz',
        'certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_tau24_all_closed_exclusion.json.gz',
        'certificates/first_I_Q2_global_uniform_rank.json.gz','certificates/first_I_Q3_reduced_open_rank.json.gz',
        'certificates/first_I_intrinsic_cubic_bound.json.gz','certificates/first_I_three_root_projective_uniform_ranks.json.gz',
        'code/first_I_closed_pencil_replay.py',spec['archive_sources'][5]['archive']]
    result={'status':'L21_ALL_S21_P_UNIT_CLOSED_CANDIDATES_NON_AS',
        'field_count':34,'coefficient_pair_count':392,'fresh_complete_positive_and_post_controls':list(controls.values()),
        'records':reports,'fresh_original_source_sha256':spec['fresh_source_sha256'],'actual_original_and_coordinate_S21_units':normalization,
        'fresh_all65_positive_rows':old,'fresh_original_pencil_quotients':fresh_quotients_report,'fresh_original_coordinates_and_G6':coordinates,
        'original_Pf_residual_recipe':{'D':witness['common_denominator'],'source_indices':witness['original_Pf_source_indices'],'numerator_input':spec['archive_sources'][5]['archive']},
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'The actual replacement second-root P identity is freshly replayed on all10 integer cubic rows before factoring its explicit denominator,frame minor and used source contents. The old Q10 restriction is identically zero and is never inverted.',
            'Every actual first37,new-quartic positive transform,Q3-rank and original post-A0 support gate is factored with exact multiplication back. L21 itself has only the obsolete second-root Q10 origin. Already excluded S21/cyclotomic/Pf curves,tau24,L2 and its actual reciprocal are removed only through their whole-curve proofs. The complete remaining support is34 irreducible fields392 pairs.',
            'Outside those fields,the regular positive41 family gives Q4rank433 and the fixed original Pf residual augmented433 bound restores PA0. At every control field,a fresh original466 minor and the uniform graph augmented466 bound restore PA0 at every embedding. Original source and coordinate normalizers are S21 units,P invertible forcesA0.',
            'Outside the controls,the exact primitive second-root frame spans the intrinsic kernel and the new positive cubic identity forces P=0. Old first/third-root positive identities and fixedG6 handle the remaining ratios;the identically zero old second-root Q10 content is not used.',
            'Twenty-six regular fields347 pairs meet the intrinsic cubic9/9/16 upper bounds. The degree10 field20 has second cubic rank8;two positive marker linear relations force a point where an original Pf is nonzero. Degree10 field19 has binary rank below2 and is instead handled by a separate complete number-field positive pencil proof.',
            'The six critical fields25 pairs plus the additional degree10 field19 have all finite/projective ratios and infinity covered by exact maximal-minor quotient gcds. All necessary RREF kernels,actual rational tau,source normalizations,D4 positive pencil identities and every affine source unit identity are freshly multiplied over the original number field. No zero finite residue is used as a characteristic-zero upper bound.'],
        'limits':['This closes L21 on the selectedS21/P-unit chart only. D4 finite exceptions and sharp quartic bound,the reflection finite intersection,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','The392 local control pairs are not added to the older39/7906 census without a separate disjointness proof.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'L21 all-closed fresh replay mismatch'
