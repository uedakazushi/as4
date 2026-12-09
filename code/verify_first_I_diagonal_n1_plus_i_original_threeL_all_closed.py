#!/usr/bin/env python3
"""Original n1 +i intrinsicratio: ThreeL necessity on all closed parents.

Fresh realcircle kernel/leftinverse,originalPf,positive polynomialweights,
two quadratic closed betaPL identities and actual J action on originalL.
"""
import argparse,hashlib,json,time
from flint import fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_n1_quadratic_circle_seven_source import run as circle
from first_I_diagonal_n1_quadratic_circle_polynomial_seven_source import run as kernel
from first_I_diagonal_n1_quadratic_circle_Pf_PL_source import run as pf
from first_I_diagonal_n1_quadratic_circle_polynomial_positive_threeL import run as positive
from first_I_diagonal_n1_quadratic_circle_original_Q_and_pairing import run as pairing
from first_I_diagonal_n1_quadratic_circle_t2_two_positive_threeL import run as closed
from first_I_diagonal_n1_actual_J_threeL_unit_action import run as actualJ

PRIOR='certificates/first_I_diagonal_n1_rational_parent_original_threeL_all_closed_and_t2_two_AS_exclusion.json.gz'
ATLAS='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
KERNEL='research_inputs/first_I_diagonal_n1_quadratic_circle_polynomial_kernel_and_leftinverse.json.gz'
SELECTOR='research_inputs/first_I_diagonal_n1_quadratic_circle_polynomial_PL_actual_indices.json.gz'
CERT='certificates/first_I_diagonal_n1_plus_i_original_threeL_all_closed_three_parents.json.gz'

def compute():
 st=time.monotonic()
 for path in[PRIOR,ATLAS,NORMAL]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 s=circle();k=kernel();f=pf();w=positive();b=pairing();c=closed();j=actualJ();units={'r','r - 1','r + 1','r^2 + 1'}
 assert{q for q,e in s['actual_all_final_original_source_denominator_factors']}<=units
 assert{q for rec in s['actual_two_normalization_scalars_norm_factors']for row in rec for q,e in row}<=units
 assert s['all84_actual_original_parent_kernel_coefficients_exact_zero']and s['all49_original_leftinverse_coefficients_exact_identity']and s['all12_nil_square_coefficients_exact_zero']
 assert k['all84_actual_parent_kernel_coefficients_exact_zero']and k['all49_actual_polynomial_leftinverse_coefficients_exact_identity']and k['all_closed_regular_circle_kernel_covered_by_inherited_rank5_and_fresh_polynomial_leftinverse'];assert{q for row in k['actual_phase_unit_scaling_factors']for q,e in row}<=units
 assert len(f['actual_original_Pf_labels'])==165 and f['all_other_original_contents_retained'];assert w['q_coefficients']==['0','1','1','-5','-5','-5','-5','1','1']and w['all_six_times210_original_phase_polynomial_coefficients_replayed_exact']
 assert b['both_parent_vectors_in_actual_pairing_kernel_exact']and b['all112_actual_pairing_coefficients_freshly_generated'];assert{q for q,e in b['actual_beta_clearing_unit_factors']}<=units
 mods=[fmpq_poly(list(map(int,rec['actual_coefficient_field_modulus'])))for rec in c['coefficient_field_cases']];r=fmpq_poly([0,1]);assert mods==[r*r-2*r-1,r*r+2*r-1]and mods[0]*mods[1]==r**4-6*r*r+1
 for phi,rec in zip(mods,c['coefficient_field_cases']):
  assert all(phi.gcd(unit)==1 for unit in[r,r-1,r+1,r*r+1,phi.derivative()]);assert rec['all_six_times462_field_phase_coefficients_replayed_exact']and rec['constant_QQ_matrix_cells']<=2000000
 assert c['native_products']<=1000000 and c['all_closed_circle_quartic_factors_covered'];assert j['all792_original_source_J_coefficients_exact']and j['all36_original_L_J_coefficients_exact']and j['all9_L_J_involution_coefficients_exact_identity']and j['actual_symmetric_U6_J_determinant']=='1'
 helpers=['code/first_I_diagonal_n1_quadratic_circle_seven_source.py','code/first_I_diagonal_n1_quadratic_circle_polynomial_seven_source.py','code/first_I_diagonal_n1_quadratic_circle_Pf_PL_source.py','code/first_I_diagonal_n1_quadratic_circle_polynomial_positive_threeL.py','code/first_I_diagonal_n1_quadratic_circle_original_Q_and_pairing.py','code/first_I_diagonal_n1_quadratic_circle_t2_two_positive_threeL.py','code/first_I_diagonal_n1_actual_J_threeL_unit_action.py'];pins=[PRIOR,ATLAS,NORMAL,KERNEL,SELECTOR,'certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz','certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz','certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+helpers
 out={'status':'ORIGINAL_N1_PLUS_I_INTRINSIC_RATIO_ALL_CLOSED_THREEL_NECESSITY_ON_ALL_THREE_PARENT_POSITIONS_COMPLETE','fresh_circle_actual_original_regular_source':s,'fresh_global_real_polynomial_seven_kernel_and_leftinverse':k,'fresh_actual165_original_Pf_and_all_PL_components':f,'fresh_polynomial_positive_all_PL_component_identities':w,'fresh_actual_nil_plus_pairing_and_originalQ':b,'fresh_both_closed_quadratic_field_positive_beta_PL_identities':c,'fresh_actual_generator_J_original_threeL_unit_action':j,'scope':'OriginalmainPunitAS,n=1,u(u2-1)(u2+1)unit,Nakayamascalar+i andintrinsicratio+i;no assumptionofThreeL orconstructedfamily. All originalAS parents are among the three by156.','circle_cover_logic':'Forh=i putu=(1-ir)/(1+ir),t=2(1-r2)/(1+r2),s=4r/(1+r2). The entire regularu domain corresponds to r(r2-1)(r2+1)unit. The actualparent normalizes to realv=(0,t-2,0,1),e=(1,0,(r+1)(r2+1)/(4r(r-1)),(r2+1)^2/(4r2(r-1))). NativepolynomialK/R givefull7kernelatallclosedr byretainedactualrank5atlas. Onlybaseunit phasechanges clear denominators.','away_closed_two_logic':'q=r(r+1)(r2+1)(r4-6r2+1),and t2-2=2*(r4-6r2+1)/(r2+1)^2. All6real/imag PLcomponents havefreshpositivePfidentities q*T. Thus awayt2=2 originalPunitAS forces allthreeoriginalLzero. Separatecomponents are PROVEN to vanish by their own identities,never inferred from a complexsum.','at_closed_two_logic':'In both QQ[r]/(r2-2r-1)andQQ[r]/(r2+2r-1),freshconstantQQsolves andALL6*462coefficientreplays give beta0*T_h=sum fieldweights*z_k*actualPf_i. Here beta=(1-i)*baseunit*beta0 is the actualnilpluspairing. OriginalAS haspairingrank2;v3=e0=1 makes beta nonzero. Thus Punit andbetaunit imply ALLthreeLzero at theseclosedvalues. No schemeemptiness or AS exclusion of allquadraticparentpoints is claimed. Original15Q are not needed in this final closedpositiveidentity.','actual_J_transfer':'J sendsu to1/u andh to1/h,so h=i to-i. It hasdet1 onoriginalU6. Freshglobaln1phasecongruence andoriginalLrows give (L0,L1,L2)^J=(2L2,-L0/3-L1-2L2/3,L0/2),a constantunitinvolution. Therefore originalLzero is preserved,withoutassumingconstructedfamilyinvariance.','combined_all_three_parent_conclusion':'Prior157coversrationalparentallclosed,witht2=2excludedthere. NewcircleandJcoverbothquadraticparentsincludingt2=2. Combinedwith156support,EVERYoriginaln1+i intrinsicratio targetAS satisfies the originalThreeL.','stage_native_product_counts':{'circle':s['native_products'],'real_kernel':k['native_products'],'actual_Pf':f['native_products'],'generic_PL_replay':w['native_replay_products'],'actual_Q_and_pairing':b['native_products'],'closed_beta_PL_replay':c['native_products'],'actual_J':j['native_products']},'limits':['Otherintrinsicratios atn1,othern originalThreeL/fullrecognition,constructedfamilyexhaustion,unconstructedPzero,otherformsandcompleteAS4remainOPEN.','Each source/identitystage keeps existing1mproducts/100kterms/40000bit/120s/2GiB andtotal600s;no aggregateallstages1mclaim.','BackendconstantQQDixoninternalproductcounts uninstrumented;candidates becomeproofonlybyfreshnativefullcoefficientreplay.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS originaln1+i ratio allclosedThreeL on allthreeparents','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'n1allclosedoriginalThreeL certificate mismatch'
