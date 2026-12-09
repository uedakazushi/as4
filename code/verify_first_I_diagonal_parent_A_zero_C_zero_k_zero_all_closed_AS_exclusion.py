#!/usr/bin/env python3
"""Original AS exclusion at intrinsic kappa=0,parent e=d, ALLclosed n/u.
Fresh literal seven/four sources, original fifteen Q, two positive cubic
S-pairs and working-unit Bezout. No CAS, finite field, or mixed final poles.
"""
import argparse,hashlib,json,time,signal,resource
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_parent_A_zero_unit_source import run as seven_parent
from first_I_diagonal_parent_A_zero_actual_nil_pairing import run as beta
from first_I_diagonal_parent_A_zero_seven_beta_Q_source import run as seven_Q
from first_I_diagonal_parent_A_zero_all_closed_source_audit import run as audit
from first_I_diagonal_parent_A_zero_C_zero_k_zero_four_source import run as four
from first_I_diagonal_parent_A_zero_C_zero_k_zero_P_source import run as actual_P
from first_I_diagonal_parent_A_zero_C_zero_k_zero_original_Q_four import run as four_Q
from first_I_diagonal_parent_A_zero_C_zero_k_zero_beta_quadric_frame import run as frame
from first_I_diagonal_parent_A_zero_C_zero_k_zero_beta_cubic_Spairs import run as cubic
from first_I_diagonal_parent_A_zero_C_zero_k_zero_positive_beta_cube import run as positive
CERT='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
SOURCE='certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz'
GLOBAL='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
ACTUAL='certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz'
NORMAL='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
ATLAS='certificates/first_I_diagonal_intrinsic_parent_ratio_geometric_atlas.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
HELPERS=['first_I_diagonal_parent_A_zero_unit_source','first_I_diagonal_parent_A_zero_actual_nil_pairing','first_I_diagonal_parent_A_zero_seven_beta_Q_source','first_I_diagonal_parent_A_zero_all_closed_source_audit','first_I_diagonal_parent_A_zero_C_zero_k_zero_four_source','first_I_diagonal_parent_A_zero_C_zero_k_zero_P_source','first_I_diagonal_parent_A_zero_C_zero_k_zero_original_Q_four','first_I_diagonal_parent_A_zero_C_zero_k_zero_beta_quadric_frame','first_I_diagonal_parent_A_zero_C_zero_k_zero_beta_cubic_Spairs','first_I_diagonal_parent_A_zero_C_zero_k_zero_positive_beta_cube']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 for path in (SOURCE,GLOBAL,ACTUAL,NORMAL,ATLAS,N1):
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 source=seven_parent();b=beta();q=seven_Q();aa=audit();f=four();pp=actual_P();fq=four_Q();fr=frame();cu=cubic();po=positive();assert f['rank']==8 and not f['remaining_nonzero_rows'];assert po['all20_original_phase_and_all_parameter_coefficients_exact']and po['all_final_denominators_are_declared_workingunits'];assert fr['rank']==8 and len(cu['records'])==15;assert aa['literal_phase_change_agrees_with_allclosed156'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[SOURCE,GLOBAL,ACTUAL,NORMAL,ATLAS,N1,'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_ORIGINAL_AS_EXCLUDED_FOR_INTRINSIC_KAPPA_ZERO_AND_PROJECTIVE_PARENT_E_D','scope':'Positive scalarNakayama+i,firstI diagonalphysicaln/u,n!=-1,0,3,regularu:u*(u-1)*(u+1)*(u2+1)!=0,mainPunitoriginalAS,intrinsicparent e=d,kappa=0. Nativeproofoutside n1;retained175allratiosgluesn1. Gaussianconjugation givesnegativeNakayamasign,samekappa0.','fresh_A_zero_unit_parent_source':source,'fresh_actual_nil_pairing':b,'fresh_A_zero_seven_beta_original_Q_source':q,'fresh_allclosed_A_zero_source_audit':aa,'fresh_C_k_zero_allclosed_four_source':f,'fresh_actual_C_four_and_P_Pf15':pp,'fresh_original_fifteen_Q_on_four_source':fq,'fresh_eight_monic_beta_quadrics':fr,'fresh_actual_original_Q_cubic_Spairs':cu,'fresh_final_allclosed_beta_cube_identity':po,'logical_bridge':'All originalAS with e=d,kappa0 obey literalparentM. WorkingunitGaussianandcoverage givesactualfour-source;alloriginalQ15 are necessary. Actualbeta=Bv(z,a)=(1-i)*(u2-1)^3/(2u3)*b. ParentKv=span(v,d),globalASrankBv2,andunitdualbasis(v,z,d,a) forcebeta!=0. Freshfinalidentity b3=sum fifteenactualoriginalQj*linearweight_j hasonlyworkingunitdenominators,soQzero givesb0,contradiction. Two primitive cubicSpaircontents p0,p1 have difference -u4(n-2)(n-1)^2(n+1) andcommonvalue atn2=4(u2+1)^2. ExactpolynomialdivisionandunitBezout removeallmixedpoles,includingoldf=n*u3+n*u+2 andg=n2*u2+1. n2itself isneverinverted. n1excludedbyretained175noratioassumptiontheorem.','retained_verification_scope':'Fullcyclicsource/globalunitcover156,globalrankBv2,intrinsicratioatlasandn1classification175 areproof/hashretaineddependencies,notfreshlyallreexecuted. ActualA0source/parentpositivecoverage,literalCb/phaseequality,beta,originalQ15,andfinalcubicoriginalcoefficientidentitiesarefreshnativechar0replays. ActualP/Pf15generatedfor sourcecolumnnormalization/researchbutnotneededfor finalcontradiction.','remaining':'GeneralA0,C!=0 or k!=0 remainsOPEN;this excludesa genuineclosedstratum e=d,kappa0,notallA0. ProperOmegaother-ratioopen150andcompleted+i174/opposite175retained. n0classification124retainedwithoutnewratioaudit. Otherclosedparentloci,originalPzerooutsideconstructed,otherforms/globalAS4OPEN.','resource_controls':'Every meaningfulstage120seconds,whole600seconds/2GiB;native1mproducts/degree100/40000bits/100kterms;noextraCAScandidatebackendinthisproof. Prior120s full/C0modulefailuresandfiniteguidesretainedasWIP,notusedasproof.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};print('PASS_ALL_CLOSED_E_D_KAPPA_ZERO_ORIGINAL_AS_EXCLUSION','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'e=d,kappa0allclosedcertificate mismatch'
