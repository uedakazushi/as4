#!/usr/bin/env python3
"""Original all-closed ThreeL necessity on the general rational+i parent.

Actual QQ(n,t) source,165directPf/full495kernelcontraction,positiveL0/M;
unitn-basisreduction,actualnilpairingandclosedQQsqrt2 positivebetaPM.
"""
import argparse,gc,hashlib,itertools,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_linear_parent_reciprocal_n_t_source import run as source
from first_I_diagonal_linear_parent_n_t_streamed_Pf_PL_source import run as originalPf
from first_I_diagonal_linear_parent_n_t_kernel_full_Pf_source import run as allPf
from first_I_diagonal_linear_parent_preconditioned_PL_targets import run as targets
from first_I_diagonal_linear_parent_nt_positive_L0_M import run as positive
from first_I_diagonal_linear_parent_n_reduced_phase_source import run as reduced
from first_I_diagonal_linear_parent_n_reduced_streamed_Pf_L0_M_source import run as reducedPf
from first_I_diagonal_linear_parent_n_reduced_nil_pairing import run as pairing
from first_I_diagonal_linear_parent_t2_two_reduced_source import run as closed
from first_I_diagonal_linear_parent_t2_two_positive_M import run as closedPositive

PRIOR='certificates/first_I_diagonal_n1_plus_i_original_threeL_all_closed_three_parents.json.gz'
ATLAS='certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
SELECTOR='research_inputs/first_I_diagonal_linear_parent_nt_positive_L0_M_actual_indices.json.gz'
CLOSEDSELECTOR='research_inputs/first_I_diagonal_linear_parent_t2_two_positive_M_actual_indices.json.gz'
CERT='certificates/first_I_diagonal_general_linear_parent_original_threeL_all_closed.json.gz'

def compute():
 st=time.monotonic()
 for path in[PRIOR,ATLAS,NORMAL]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 def stage(fn):result=fn();gc.collect();assert time.monotonic()-st<600;return result
 s=stage(source);f=stage(originalPf);a=stage(allPf);m=stage(targets);w=stage(positive);r=stage(reduced);rf=stage(reducedPf);b=stage(pairing);c=stage(closed);cw=stage(closedPositive);units={'t','t - 2','t + 2'}
 assert s['all_actual_C_basis_and_seven_source_xi_odd_parts_exact_zero']and s['all84_parent_kernel_coefficients_exact_zero']and s['all49_projection_coefficients_exact_identity'];assert s['actual_selected_nonzero_L_target_labels']==[[0,'xi_odd'],[1,'xi_odd'],[2,'xi_odd']]
 assert{q for q,e in s['actual_common_D_factors']+s['actual_symmetric_frame_det_norm_numerator_factors']+s['actual_symmetric_frame_det_norm_denominator_factors']+s['actual_antisymmetric_frame_norm_numerator_factors']+s['actual_antisymmetric_frame_norm_denominator_factors']}<=units;assert s['original_mainP_unit_equivalent_to_descended_mainP_unit']
 assert f['status']=='EXACT_ALL165_ORIGINAL_LINEAR_PARENT_NT_PF_AND_ALL_THREE_PL_TARGETS'and len(f['row_files'])==165;assert a['all84_actual_CV_coefficients_exact_zero']and a['fresh_actual_first_8Pf_all_coefficients_exact'];assert{q for q,e in a['actual_E_baseunit_factors']}<=units;assert len(a['row_files'])==495 and set(map(tuple,a['original_Pf_labels']))==set(itertools.combinations(range(12),8));assert a['native_products']<=1000000
 assert m['all7_original_L2_equals_minus_half_L0_coefficients_exact']and m['original_threeL_zero_equivalent_to_L0_and_M_zero_everywhere'];assert w['actual_target_scalar_polynomials_in_t']==[[-2,1],[-2,0,1]]and w['all_two_times210_phase_n_t_polynomial_coefficients_replayed_exact'];assert w['candidate_constant_QQ_matrix_cells']<=2000000
 assert r['all49_phase_inverse_coefficients_exact_identity']and r['all49_full_source_left_inverse_coefficients_exact_identity']and r['all84_full_C_unit_kernel_coefficients_exact_zero']and r['all_final_phase_poles_are_only_base_t_units'];assert len(rf['row_files'])==165;assert b['all112_actual_pairing_coefficients_fresh']and b['both_parent_vectors_in_pairing_kernel_exact'];assert{q for q,e in b['actual_beta_unit_content_factors']}<=units
 assert c['additional_closed_n_unit_factor_order']==['n','n-1','n+1','n-3'];assert cw['all462_phase_and_all_n_and_both_field_coefficients_replayed_exact']and cw['no_extra_closed_n_values_excluded']and cw['constant_QQ_matrix_cells']<=2000000
 helpers=['code/first_I_diagonal_linear_parent_reciprocal_n_t_source.py','code/first_I_diagonal_linear_parent_n_t_streamed_Pf_PL_source.py','code/first_I_diagonal_linear_parent_n_t_kernel_full_Pf_source.py','code/first_I_diagonal_linear_parent_preconditioned_PL_targets.py','code/first_I_diagonal_linear_parent_nt_positive_L0_M.py','code/first_I_diagonal_linear_parent_n_reduced_phase_source.py','code/first_I_diagonal_linear_parent_n_reduced_streamed_Pf_L0_M_source.py','code/first_I_diagonal_linear_parent_n_reduced_nil_pairing.py','code/first_I_diagonal_linear_parent_t2_two_reduced_source.py','code/first_I_diagonal_linear_parent_t2_two_positive_M.py'];pins=[PRIOR,ATLAS,NORMAL,SELECTOR,CLOSEDSELECTOR,'certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz','certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz','certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json']+helpers
 out={'status':'ORIGINAL_GENERAL_RATIONAL_PLUS_I_PARENT_THREEL_NECESSITY_ALL_CLOSED_COMPLETE','scope':'OriginalmainPunitAS firstI diagonal n!=-1,0,3,u(u2-1)(u2+1)unit,Nakayamascalar+i,intrinsicratio+i,parent(A,C)=(1/u,(1-n)/u). NoThreeL orconstructedfamilyassumption.','fresh_reciprocal_all_n_original_seven_source':s,'fresh_direct_original165Pf_and_PL':f,'fresh_full495Pf_by_unit_kernel_exterior_identity':a,'fresh_original_L0_M_target_change':m,'fresh_positive_t_minus_two_PL0_and_t2_minus_two_PM':w,'fresh_unit_n_reduced_phase_change_and_source':r,'fresh_n_reduced_original165Pf_and_PL0_PM':rf,'fresh_actual_nil_plus_pairing_and_primitive_beta':b,'fresh_closed_t2_two_all_n_source':c,'fresh_closed_positive_beta_PM_identity':cw,'allclosed_argument':'Workfirstn!=-1,0,1,3. Unitnormalizations removeonlyn,n+-1,n-3,t,t+-2. Exact(t-2)T_L0 positivePfidentityandPunit forceL0=0atALLregularclosedt;L2=-L0/2. Exact(t2-2)T_M givesM=3L1+nL0=0awayt2=2. Ont2=2,a unit phasechange withno n denominators andactualnilpairingbeta=(1-i)*(t2-4)^3*primitivebeta givesprimitivebeta*T_M=sumW*z*actualPf overQQsqrt2[n],ALLncoefficientsandbothfieldcoefficientsnativeexact. ASnilpairingrank2 andv3=e0=1forceprimitivebetaunit;PunitthenforcesM0. ThusThreeLholdforALLclosedt. At n1 usecompleted158,so no n1holeisreintroduced.','reciprocal_parent_physical_vectors':'v=(0,t-2,0,1),e=(1,0,-1/(t+2),2(n-1)/(t2-4));allactualC/sourceoddparts0,originalLpurexiodd;Donlyt,t+-2andmainPframeunit=-4(t2-4).','full_Pf_derivation':'C_D*V=0,V11=E=4096unit. Contractioni_V(C_D^4)=0 gives E*Pf(I,11)=sum_j(-1)^position Vj*Pf(I,j). All84kernelcoefficientsandonefreshactual8Pf auditverify the realization/signs;theuniversalexterioridentityprovesall330additionalrows. No330directPfregenerationclaim.','unit_phase_reduction':'B2<-B2+(n/t)B1-(n/2)B4,thenB1<-B1+B3-(t/2)(B4+B5). Trackedinverse/leftinversevalidALLnwithonlybase t poles;ncolumnprofile1,0,1,1,1,1,0. OriginalC ndegree2,clearedL0 ndegree2,M ndegree1.','actual_primitive_beta':'(-t/8,0,(t2-4)/8,-t/2,(t2-2)/4,-t2/4,0),independentofn;times(1-i)(t2-4)^3 isactualpairingB12.','limits':['Generalquadraticparentpositions,otherintrinsicratiosincludingremainingn1ratios,constructedfamilyexhaustion,unconstructedPzero,otherformsandcompleteAS4remainOPEN.','N0 originalASclassification retained;thisstatement doesnotextendtheunprovedn0parentatlas.','Eachmeaningfulsourcechain/replaykeeps1mproducts/100kterms/40000bit/120sstages/2GiB,total600s;noaggregateallhelpers1mclaim.','Finiteindicesarecandidateonly;constantQQDixoninternalproductsuninstrumented;freshnativewholecoefficientidentitiesaretheevidence.'],'native_products':{'reciprocal_source':s['native_products'],'direct165':f['native_products'],'full495_chain_including_direct165':a['native_products'],'positive_L0_M':w['native_replay_products'],'unit_phase_reduction':r['native_products'],'n_reduced165':rf['native_products'],'pairing':b['native_products'],'closed_source':c['native_products'],'closed_beta_PM':cw['native_products']},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS originalgeneralrational+i parent ThreeL ALLclosedn,t','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'generalrationalparentallclosedoriginalThreeL certificate mismatch'
