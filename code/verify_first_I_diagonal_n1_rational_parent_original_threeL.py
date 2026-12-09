#!/usr/bin/env python3
"""All closed original n1 rational+i parent: ThreeL and t2=2 AS exclusion.

Fresh reciprocal source,Pf,polynomial weights,original15Q and nil pairing.
At t2=2 independently replay fixed candidate weights in the quartic field;
neither Singular output nor finite-field membership is accepted as proof.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_n1_rational_descended_t_source import run as descend
from first_I_diagonal_n1_rational_descended_t_165Pf_PL_source import run as pf
from first_I_diagonal_n1_rational_t_polynomial_positive_threeL import run as positive
from first_I_diagonal_n1_rational_t_original_fifteenQ import run as quadrics
from first_I_diagonal_n1_rational_t_nil_pairing import run as pairing
from first_I_diagonal_n1_rational_t2_two_numberfield_ideal_input import run as closed
from first_I_diagonal_n1_rational_t2_two_beta_positive_replay import run as beta,WEIGHTS

CERT='certificates/first_I_diagonal_n1_rational_parent_original_threeL_all_closed_and_t2_two_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
SELECTOR='research_inputs/first_I_diagonal_n1_rational_t_polynomial_PL_actual_indices.json.gz'

def compute():
 st=time.monotonic();old=archive(PRIOR);normal=archive(NORMAL)
 for data in [old,normal]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 s=descend();f=pf();w=positive();q=quadrics();b=pairing();c=closed();r=beta()
 units={'t','t - 2','t + 2'}
 assert s['all_actual_C_basis_and_seven_source_xi_odd_parts_exact_zero']and s['all84_parent_kernel_coefficients_exact_zero']and s['all49_projection_coefficients_exact_identity']
 assert s['actual_selected_nonzero_L_target_labels']==[[0,'xi_odd'],[1,'xi_odd'],[2,'xi_odd']]
 assert{p for p,e in s['actual_common_D_factors']+s['actual_symmetric_frame_det_norm_numerator_factors']+s['actual_symmetric_frame_det_norm_denominator_factors']+s['actual_antisymmetric_frame_norm_numerator_factors']+s['actual_antisymmetric_frame_norm_denominator_factors']}<=units
 assert s['original_mainP_unit_equivalent_to_descended_mainP_unit']and len(f['actual_original_Pf_labels'])==165 and f['L2_equals_minus_half_L0_exact']
 assert w['q_coefficients']==['0','8','0','-6','0','1']and w['all_two_times210_original_phase_polynomial_coefficients_replayed_exact']
 assert{p for p,e in q['actual_common_D_factors']}<=units
 assert b['all112_pairing_coefficients_freshly_generated']and b['both_parent_vectors_in_pairing_kernel_exact']and b['candidate_has_zero_nil_plus_pairing']
 assert r['all_original_source_coefficients_remultiplied_and_reduced_exact']and r['source_count']==181 and r['native_products']<=1000000
 helpers=['code/first_I_diagonal_n1_rational_descended_t_source.py','code/first_I_diagonal_n1_rational_descended_t_165Pf_PL_source.py','code/first_I_diagonal_n1_rational_t_polynomial_positive_threeL.py','code/first_I_diagonal_n1_rational_t_original_fifteenQ.py','code/first_I_diagonal_n1_rational_t_nil_pairing.py','code/first_I_diagonal_n1_rational_t2_two_numberfield_ideal_input.py','code/first_I_diagonal_n1_rational_t2_two_beta_positive_replay.py']
 pins=[PRIOR,NORMAL,SELECTOR,WEIGHTS,'certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz','certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+helpers
 out={'status':'ORIGINAL_N1_RATIONAL_PLUS_I_PARENT_ALL_CLOSED_THREEL_NECESSITY_AND_T2_TWO_AS_EXCLUSION_COMPLETE','scope':'OriginalmainPunitAS,n=1,u(u2-1)(u2+1)unit,kappa=+i,rationalparent(A,C)=(1/u,0);no assumptionofThreeL or constructedfamily.','fresh_reciprocal_original_seven_source':s,'fresh_actual165_original_Pf_and_PL':f,'fresh_polynomial_positive_PL_identities':w,'fresh_original15Q_both_xi_components':q,'fresh_actual_nil_plus_pairing':b,'fresh_closed_quartic_numberfield_original_source':c,'fresh_closed_positive_beta_identity_replay':r,'generic_closed_argument':'q=t*(t2-4)*(t2-2). All source/target normalizations divide only t,t+-2. Awayt2=2,rank6 of originalC andunitP imply actualL0=L1=L2=0 by the positivePfidentities.','exceptional_closed_argument':'At t2=2 set a=u,phi=a4+1,t=a-a3,xi=a+a3. OriginalQ have BOTH components Qeven+xi*Qodd;no unjustified separatecomponentvanishing. Fixed weights give beta/(1-i) in(original15Q,165actualPf,rP-1),verified at all coefficientfield and phase/r coefficients. Setr=1/P at an originalAS point. Then beta=0. Both intrinsic parent vectors lie in the actualnilpluspairing kernel,v3=e0=1,so beta=B12=0 makes the entire pairingzero,contrary to the retained allclosed originalAS nilpairingrank2 theorem. Thus the two closedt values have no targetAS on thisrationalparent. Allfouru embeddings are included.','explicit_closed_beta_div_one_minus_i':'t*z0-2*t*z1+4*z2+4*t*z3+4*z5','limits':['This completes only the n1rational+i parent. The two quadraticn1parentpositions,othern/ratios,constructedfamily recognition andcompleteAS4remainOPEN.','No assertion that the original necessaryQ/Pf scheme is empty at t2=2:it has Punitpoints with zero nilpairing,and those are non-AS.','BackendQQDixon and Singular discovery internal product counts are uninstrumented;native polynomial/fullcoefficient replays are the mathematical evidence. Each bounded source/replay stage preserves its existing1mproduct/120s/2GiB caps;no globalone-million-total claim.'],'stage_native_product_counts':{'reciprocal_source':s['native_products'],'Pf_source':f['integer_products'],'polynomial_PL_replay':w['native_replay_products'],'original15Q':q['native_products'],'nilpairing':b['native_products'],'closed_source':c['native_products'],'closed_beta_replay':r['native_products']},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS originaln1rationalparent allclosedThreeL and exceptionalclosedASexclusion','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'n1rationalparent originalallclosedThreeL certificate mismatch'
