#!/usr/bin/env python3
"""All-closed original quadratic-parent source reduction, not ThreeL necessity."""
import argparse,gc,hashlib,itertools,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_quadratic_parent_r_s_source import run as source
from first_I_diagonal_quadratic_parent_r_s_polynomial_seven_source import run as basis
from first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source import run as originalL
from first_I_diagonal_quadratic_parent_r_s_nil_pairing import run as pairing
from first_I_diagonal_quadratic_parent_r_s_unit_congruence_Pf_E_O_M_source import run as directPf
from first_I_diagonal_quadratic_parent_r_s_unit_congruence_full_Pf_source import run as fullPf

ATLAS='certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz'
GLOBAL='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
PRIOR='certificates/first_I_diagonal_general_linear_parent_original_threeL_all_closed.json.gz'
FIXED='research_inputs/first_I_diagonal_general_quadratic_parent_rs_polynomial_seven_basis.json.gz'
CERT='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'

def compute():
 st=time.monotonic()
 for path in [ATLAS,GLOBAL,NORMAL,PRIOR]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 def stage(fn):
  result=fn();gc.collect();assert time.monotonic()-st<600;return result
 a=stage(source);b=stage(basis);l=stage(originalL);beta=stage(pairing);f=stage(directPf);ff=stage(fullPf)
 units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'}
 assert a['all84_actual_parent_kernel_even_y_odd_coefficients_exact_zero']and a['all49_actual_inherited_leftinverse_even_y_odd_coefficients_exact_identity']and a['physical_parent_normalized_by_unit_e3_without_e0_gate'];assert a['actual_unit_kernel_index']==10
 assert {q for q,e in a['actual_all_source_denominator_factors']}<=units
 assert b['all84_actual_M_kernel_coefficients_exact_zero']and b['all84_inherited_source_comparison_even_odd_exact']and b['all49_actual_leftinverse_coefficients_exact_identity']and b['all_closed_inherited_kernel_covered_without_extra_gates'];assert {q for q,e in b['actual_source_denominator_factors']+sum(b['actual_coordinate_change_det_double_norm_factors'],[])}<=units
 assert l['all49_scaled_leftinverse_coefficients_exact_identity']and l['all21_E_O_M_relations_to_original_six_L_components_exact']and l['all7_raw_L0_y_odd_equals_minus_even_over_rs_coefficients_exact']and l['original_ThreeL_zero_iff_selected_E_M_zero_on_all_regular_closed_points'];assert l['actual_selected_preconditioned_E_O_M_labels']==['L0_even','L0_y_odd','3L1_y_odd+nL0_y_odd'];assert {q for rec in l['actual_phase_unit_scale_factors']for row in rec for q,e in row}<=units
 assert beta['all112_pairing_coefficients_generated_from_actual_F_C']and beta['both_v_e_in_pairing_kernel_exact']and beta['actual_unit_frame_determinant']==1;assert {q for row in beta['actual_beta_unit_factorization']for q,e in row}<=units
 row=beta['actual_primitive_beta_row'];assert all(not c['real']and not c['imag']for c in row[:6]);assert row[6]['real']==[[[0,0],'-512']]and not row[6]['imag']
 assert len(f['row_files'])==165 and f['all_actual_C_entry_congruence_division_identities_exact'];assert len(ff['row_files'])==495 and ff['all84_actual_CV_coefficients_exact_zero']and ff['fresh_actual_first_8Pf_all_coefficients_exact'];assert set(map(tuple,ff['original_Pf_labels']))==set(itertools.combinations(range(12),8));assert {q for q,e in ff['actual_E_baseunit_factors']}<=units;assert ff['native_products']<=1000000
 helpers=['code/first_I_diagonal_quadratic_parent_r_s_source.py','code/first_I_diagonal_quadratic_parent_r_s_polynomial_seven_source.py','code/first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source.py','code/first_I_diagonal_quadratic_parent_r_s_nil_pairing.py','code/first_I_diagonal_quadratic_parent_r_s_unit_congruence_Pf_E_O_M_source.py','code/first_I_diagonal_quadratic_parent_r_s_unit_congruence_full_Pf_source.py']
 pins=[ATLAS,GLOBAL,NORMAL,PRIOR,FIXED,'certificates/first_I_diagonal_n1_plus_i_original_threeL_all_closed_three_parents.json.gz','certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz','certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json']+helpers
 out={'status':'ALL_CLOSED_GENERAL_QUADRATIC_PARENT_J_QUOTIENT_GLOBAL_POLYNOMIAL_SEVEN_SOURCE_COMPLETE','scope':'OriginalfirstI diagonal n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparenth2-(n-1)h+1=0,(A,C)=(h/u,-(h+1)/u). Full source includes n1. NoThreeL orconstructedfamily assumption.','fresh_actual_J_quotient_original_source':a,'fresh_polynomial_seven_basis_and_inherited_unit_comparison':b,'fresh_original_threeL_even_odd_reduction_to_two_targets':l,'fresh_actual_nil_pairing_and_phase6_AS_unit':beta,'fresh_original165Pf_via_unit_C_congruence':f,'fresh_full495Pf_via_actual_unit_kernel':ff,'mathematical_reduction':'y2=s,u=(1+y)/(1-y),h=(1+r*y)/(1-r*y),n=(3+r2s)/(1-r2s),t=2(1+s)/(1-s). Bothquadraticparentsarecoveredbyallr,andJ actsasy->-y. Actualphysicalv=(0,4s/(1-s),0,1),e=(4s(1-rs)/(1-s)^2,0,s(r-1)/(1-s),1),a=(-1,0,(1-s)/(4s),0),b=(0,1,0,0). Frame(v,b,e,a)det1. Originalcomplexfull7sourceandactualC descendwithfreshallcoefficientchecks. A realpolynomialB withunitold-coordinatechangeandunitleftinversecoversALLclosedregularrs,includingn1.','original_threeL_exact_equivalence':'LetE=L0_even andM=(3L1+nL0)_yodd beforeunitrowclearing. Nativecoefficients giveL0_yodd=-E/(rs),2L2_even=E,2L2_yodd=E/(rs),(3L1+nL0)_even=0. ThusL0=(1-y/(rs))*E and3L1+nL0=y*M. Normof1-y/(rs)=(r2s-1)/(r2s),a baseunit; yisunit. OriginalThreeLzeroiffE=Mzero atEVERYclosedregularrs. Phase/rowclearingsarebaseunits.','actual_AS_pairing_condition':'ActualBv(b,a)=(1-i)*baseunit*(-512z6),all112coefficients/skew/parentkernelsfresh. UnitframeandoriginalASnilpairingrank2implyz6nonzero. No constructedfamily assumption.','necessary_Pf_source':'All495actual8PfnecessaryforrankC<=6;165exclude10directlyrecursedafterunitdiagonalCcongruencewithoriginalunitledgersrestored. OriginalC*V=0,V10=Eunit givesremaining330byexteriorcontraction,withall84kernelcoefficientsandonefreshdirect8Pfsignaudit. OriginalmainPunit ispreservedbytheseunitoperations.','remaining':'GENERALQUADRATICPARENT ThreeL NECESSITY IS NOT YET PROVED. The remaining exact implications are Punit,z6unit,actualall495Pfzero =>twooriginallinearE/Mzero. FiniteweightedspansandinterpolatedweightsareonlydiscoveryuntilnativeallQQ[r,s]coefficientreplay. Otherintrinsicratios,constructedrecognition,unconstructedPzero,otherformsandglobalAS4remainOPEN.','resource_controls':'Eachmeaningfularithmeticstage keeps100degree/40000bit/100kterms/1mproducts,120sstages/600swhole/2GiB;integerpolynomialproductskeep24000degree. Full495chainincludingdirect165has<=1mproducts;noaggregateallhelpers1mclaim. Stoppedhistorical600sdiscoverypreservedseparately;freshunitcongruencechainisindependentandmustcompareexistingimmutablebytes.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS allclosedgeneralquadraticparentglobalpolynomial7andfull495source;ThreeLnecessityremainsOPEN','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'generalquadraticparentglobalpolynomialsource certificate mismatch'
