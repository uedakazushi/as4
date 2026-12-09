#!/usr/bin/env python3
"""All closed D4 candidates,including every actual new flag/Pf exception.

Fresh controls,original466 minors,global positive D4 polynomial identities,
and exact local affine flags on all28 critical coefficient fields.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities
from first_I_degree4_rank_syzygies import sources,matrix_at
from first_I_D4_closed_controls import inventory,A,B
from first_I_D4_critical_affine_replay import replay_case
from first_I_uniform_cubic_rank import Units
from verify_first_I_reflected_curves_all_closed import integer,QC
from verify_first_I_D4_closed_exclusion import compute as old_D4_compute
from replay_first_I_single_flag_exceptions import replay
from first_I_A0_scalar_factors import compute as scalar_inventory
from first_I_tau24_A0_probe import up
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_D4_all_closed_exclusion.json.gz'
DISC='research_inputs/first_I_D4_closed_control_discovery.json.gz'
FLAGS='research_inputs/first_I_D4_critical_affine_flags.json.gz'
FALLBACK='research_inputs/first_I_D4_collision_affine_unit.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second all-closed D4 replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    frozen=archive(DISC);local=archive(FLAGS);fallback=archive(FALLBACK)
    for record in[frozen,local,fallback]:
        for path,digest in record['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    scratch=ROOT/'work/first_I_D4_all_closed_exclusion_verify';scratch.mkdir(exist_ok=True);spec,data=sources(scratch/'raw');assert spec['fresh_source_sha256']==frozen['fresh_original_source_sha256']==local['fresh_original_source_sha256']==fallback['fresh_original_source_sha256']
    parent=scratch/'raw/work';model=json.loads((parent/'5889_double_surface_conditional_model.json').read_text());extra=json.loads((parent/'5894_double_surface_conditional_source_report.json').read_text());rows=json.loads((parent/'5900_conditional_parameter_module.json').read_text())['targets']
    text,Stexts,controls,candidates,new,newrecipes=inventory(model);assert controls==frozen['controls']and new==frozen['new_D4_controls']and newrecipes==frozen['new_actual_recipes'];assert set(candidates)=={tuple(r['field_polynomial'])for r in frozen['records']}
    assert len(candidates)==45 and sum(len(c)-1 for c in candidates)==935
    oldD4=archive('certificates/first_I_D4_closed_exclusion.json.gz');assert old_D4_compute(oldD4['certificate'])==oldD4
    # The reused generic A0 proof remains regular off its actual scalar
    # inventory;D4 itself is only the discarded old pencil-rank gate.
    inv=scalar_inventory(scratch/'A0_scalar_inventory');assert inv==archive('research_inputs/first_I_A0_scalar_factors.json')
    for r in inv['factors']:assert text(r['polynomial']),'actual original A0 factor identically zero on D4'
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');coord=coordinate_identities(model,rows,eight,geom,[])
    fresh=replay(scratch/'all65');fresh.pop('seconds');assert fresh==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    actual=model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator'],geom['coordinate_D'],'12*k*(k-1)']+[r['normalizer']for r in coord['fresh_raw_normalizers']]+coord['A1_A2_images_only_m0_m1_coefficients']+fresh['generic_structure']['cleared_relation_normalizers']
    prior=archive('certificates/first_I_reflected_curves_all_closed.json.gz');actual += [r['determinant']for r in prior['fresh_coordinate_determinants']];S=Units(Stexts);units=[]
    for s in actual:
        v=S.test(integer(fmpq_mpoly(s,QC)));assert v is not None;units.append({'polynomial':s,'S21_unit':v})
    by_index={q['field_index']:q for q in local['records']};assert len(by_index)==28;points=[];reports=[];ordinary=critical=0
    for index,r in enumerate(frozen['records']):
        g=fmpz_poly(r['field_polynomial']);c,ff=g.factor();assert g.degree()==r['degree']and len(ff)==1 and ff[0]==(g,1)
        assert B%g and all(up(text(s).num)%g for s in Stexts)
        w=r['witness'];p,k,tau=w['prime'],w['k'],w['tau'];assert int(g.leading_coefficient())%p and int(g(k))%p==0 and int(B(k))%p and(int(A(k))-tau*int(B(k)))%p==0
        point=Point(k,tau,p);assert all(point.scalar(s)for s in Stexts);M=matrix_at(data,k,tau,p,708);minor=w['source466_minor'];assert minor['rank']==466 and len(minor['rows'])==len(minor['columns'])==466
        determinant=int(nmod_mat([[M[i,j]for j in minor['columns']]for i in minor['rows']],p).det());assert determinant and determinant==minor['determinant_modp']
        zeros=[q['label']for q in new if not fmpz_poly(q['polynomial'])%g];assert zeros==r['zero_new_D4_controls']
        item={'field_index':index,'degree':r['degree'],'field_polynomial':r['field_polynomial'],'point':{'prime':p,'k':k,'tau':tau},'actual_original466_minor':minor,'new_positive_flag_controls_zero_in_field':zeros}
        if zeros:
            assert index in by_index;proof=replay_case(r,by_index[index],geom,eight,model,data,fallback,start+600);item.update(status='ALL_EMBEDDINGS_LOCAL_POSITIVE_AFFINE_FLAGS',critical_pencil_proof=proof);critical+=r['degree']
        else:
            assert index not in by_index;item['status']='ALL_EMBEDDINGS_GLOBAL_D4_POSITIVE_FLAG_UNITS';ordinary+=r['degree']
        reports.append(item);points.append(point)
        print('PASS_D4_ALL_CLOSED_FIELD',index,'degree',r['degree'],item['status'],'seconds',time.monotonic()-start,flush=True)
    assert len(reports)==45 and ordinary==534 and critical==401
    coords=coordinate_identities(model,rows,eight,geom,points)
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');assert len(support['finite_residual_factored_polynomial'])==28 and support['finite_set_coefficient_pair_bound']==84208
    pins=[DISC,FLAGS,FALLBACK,'certificates/first_I_graph_quartic_upper_bound_D4.json.gz','certificates/first_I_D4_closed_exclusion.json.gz',
        'certificates/first_I_tau24_all_closed_exclusion.json.gz','certificates/first_I_L2_all_closed_exclusion.json.gz','certificates/first_I_L21_all_closed_exclusion.json.gz',
        'certificates/first_I_global_AS_coefficient_support.json.gz','code/first_I_number_field_source_pf.py','code/first_I_D4_critical_affine_replay.py']
    result={'status':'D4_ALL_CLOSED_NON_AS_AND_SELECTED_AS_COEFFICIENT_SUPPORT_ONLY_EXPLICIT_E',
        'field_count':45,'coefficient_pair_count':935,'ordinary_positive_flag_field_count':17,'ordinary_positive_flag_pair_count':534,'critical_affine_flag_field_count':28,'critical_affine_flag_pair_count':401,
        'fresh_actual_original_source_sha256':spec['fresh_source_sha256'],'fresh_complete_controls':controls,'fresh_new_D4_actual_recipes':newrecipes,
        'fresh_all_global_Qk_D4_pencil_kernel_marker_Pf_identities':True,'fresh_original_A0_scalar_inventory':inv,'actual_original_and_coordinate_S21_units':units,
        'fresh_all65_positive_rows':fresh,'fresh_original_coordinates_and_G6':coords,'records':reports,
        'remaining_selected_AS_coefficient_support':support['finite_set_definition'],'remaining_selected_coefficient_pair_upper_bound':84208,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'Every old A0 and new D4 positive-pencil/flag/Pf unit is freshly constructed and factored. The only identically zero old support factor is the obsolete old D4 pencil-rank gate. All actual original A0 scalars are nonzero functions on D4. Outside the45 control fields,the original positive A0 proof and the global new D4 positive flags therefore specialize at every closed point.',
            'At every control field,a fresh original466 minor at a full-degree good-prime root is nonzero,hence nonzero in the characteristic-zero field and every embedding. The sharp D4 augmented466 upper bound restores originalPA0 membership without inverting any old weight pole. Original source and coordinate normalizers are S21 units,P invertible forcesA0.',
            'All actual Q[k] identities of the new D4 positive pencil,all28 maximal minors,polynomial kernels and marker flags are freshly replayed. In17 fields534 pairs,every chosen scalar/minor/Pf control is nonzero modulo the original irreducible polynomial,so the same entire proof holds over that field and every embedding.',
            'In the28 critical fields401 pairs,the gcd of all actual maximal-minor quotients gives every finite critical ratio,including collisions/additional ratios. Infinity is checked separately. Every actual RREF kernel is reconstructed. Required-marker-zero kernels are excluded directly.',
            'In each remaining marker chart,the quadratic parts of the actual restricted original Q are eliminated by explicit scalar combinations. Every resulting affine linear relation is freshly multiplied on all number-field coefficients. Their necessary solution space is parameterized completely and the process repeats. A nonzero constant relation,an actual nonzero Q at the forced point,or an actual original nonzero Pf at that point gives a contradiction. Pf values are independently recomputed with whole-polynomial B-clears.',
            'The one degree2 merged-root case has a two-variable necessary space after the positive linear flag. Its separate actual Q,P*z-1 and original border Pf unit identity is freshly reconstructed and multiplied on every coefficient. No native Groebner computation is called by this verifier.',
            'Thus all closed D4 candidates in the selected S21/P-unit chart are non-AS. The other four common support curves were already all-closed excluded. The five-curve support theorem consequently leaves only E=V(P,rho(P)) intersect S21,with its proved84208 coefficient-pair bound. This does not count candidate algebra isomorphism classes.'],
        'limits':['Only necessary selected-chart coefficient support is reduced to E;the finite E points are not classified or AS-excluded here.','Other charts,AS sufficiency,all isomorphisms and fullAS4 remain open.','The935 control pairs are not added to the older39/7906 census without a disjointness proof.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'all-closed D4 replay mismatch'
