#!/usr/bin/env python3
"""Global allclosed rational-parent original AS <=> constructed h1 K4 Punit."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_linear_parent_global_constructed_plane_all_closed import compute as plane
from first_I_diagonal_linear_parent_plane_conic_source import run as source
from first_I_diagonal_linear_parent_plane_Pf_conic_quotients import run as quotients
from first_I_diagonal_linear_parent_plane_quotient_quadric_frame import run as frame
from first_I_diagonal_linear_parent_plane_small_P_membership import run as reduceP
from first_I_diagonal_linear_parent_plane_residual_positive_P import run as residual
from first_I_diagonal_linear_parent_plane_positive_P_conic_identity import run as positive
PLANE='certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_plane_all_closed.json.gz'
SUFF='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'
H1='certificates/first_I_diagonal_h1_flat_four_cover.json.gz'
QUAD='certificates/first_I_diagonal_all_quadratic_parents_global_original_AS_constructed_K4_all_closed.json.gz'
ATLAS='certificates/first_I_diagonal_plus_i_original_AS_parent_support_etale_three_and_unit_seven_source_nil_pairing.json.gz'
N1ATLAS='certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz'
CERT='certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_K4_all_closed.json.gz'
def compute():
 st=time.monotonic()
 for path in (PLANE,SUFF,H1,QUAD,ATLAS,N1ATLAS):
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 p=plane();assert p==archive(PLANE);s=source();q=quotients();f=frame();r=reduceP();b=residual();v=positive();assert s['actual_direct_original_necessary_monic_Q']['all6_direct_original_plane_Q_coefficients_exact'];assert not s['actual_reduced_conic_targets'][0];assert q['all135_phase4_quotient_coefficients_replayed_exact'];assert b['all75_full_frame_positive_coefficients_exact']and b['successful_candidate']['all_ten_actual_P_coefficients_exact'];assert v['all21_phase5_positive_identity_coefficients_exact']and v['all12_original_two_conic_coefficients_exact']and v['all_final_denominators_base_workingunits_only']
 helpers=['code/first_I_diagonal_linear_parent_plane_conic_source.py','code/first_I_diagonal_linear_parent_plane_Pf_conic_quotients.py','code/first_I_diagonal_linear_parent_plane_quotient_quadric_frame.py','code/first_I_diagonal_linear_parent_plane_small_P_membership.py','code/first_I_diagonal_linear_parent_plane_residual_positive_P.py','code/first_I_diagonal_linear_parent_plane_positive_P_conic_identity.py'];pins=[PLANE,SUFF,H1,QUAD,ATLAS,N1ATLAS]+helpers
 out={'status':'ALL_CLOSED_RATIONAL_PARENT_ORIGINAL_AS_IFF_CONSTRUCTED_H1_K4_INDIVIDUAL_PUNIT_COMPLETE','fresh_original_allclosed_h1_plane_recognition':p,'fresh_literal_h1_two_conic_source':s,'fresh_actual_fifteen_Pf_second_conic_quotients':q,'fresh_quotient_quadric_frame':f,'fresh_actual_mainP_monic_reduction':r,'fresh_actual_remaining_quotient_positive_P_identity':b,'fresh_full21_positive_P_conic_identity':v,'scope':'Original+i intrinsicratio+i rationalparent(A,C)=(1/u,(1-n)/u),n!=-1,0,3,regularu. ALLclosednincludingn1:originalAS iffconstructedh1K4individualPunitpoint. AllKoszul/fullG(rho),Jisomorphisms/AutGm/nonidentityunipotentsabsent retained134.','logical_bridge':'Fresh173givesALLclosedoriginalAS=>h1topplane. Literalh1conicsatactualSFWcolumnunits172:first=unit*monicQ,secondmodQhasworkingunitFWcoefficient. A DIRECTliteraloriginalQplaneequationwithunitW2coefficientverifiesmonicQnecessityINCLUDINGn1 independentlyofopen_n1sixframe. Actual15Pf=T*qi modQ withALL135coefficientsreplayed. ThreeunitquadricsreducePto2components. AllcubicSpairremaindersvanishandarenotusedasfalseproof. Remainingactualquotientrow7hasnonunitK=n*u2-u4-u2-1;P_remainder=(baseunit*K)*F*row7,notinverseK. All75fullframecoefficientsandall10Pcoefficientsreplayed. LiteralP*T=Q*cubicweight+sum15actualPf_i*linearweight_i verifiedALL21coefficientswithFINALbaseunitdenominatorsONLY,no n-1 orK orL/H/q0 poles. OriginalPunit=>bothliteralh1conicszero atALLclosedvalues. Fulltop5inverse172identifiesoriginaltensorwithconstructedh1K4. Retained134givesconverseKoszulAS/fullisomorphisms/AutGm.','unified_three_parent_corollary':'CombinefreshALLclosedrationalrecognitionwithcompleted171ALLquadraticrecognitionandretained155/156ALLclosedparent-supportatlas: EVERYoriginal+i intrinsicratio+i ASwithn!=-1,0,3,regularu isexactlyanindividualPunitpointofthethreephysicalconstructedK4branches,abstractK12. ConverselyallthesePunitpointsareKoszulAS;fullG(rho)/JisomorphismsandAutGm/no nontrivialunipotents apply. No geometricpointcount/freenessbeyondretainedfullisomorphismcriterionisasserted.','verification_scope':'Freshoriginal-to-plane173andnewconicidentities. ConstructedASsufficiency/Koszul/isomorphism134 andparentatlas155/156areproof/hashcheckedretaineddependencies,notallreexecutednow.','remaining':'OtherintrinsicratiosincludingproperparentOmega closedcomplement andminus-i n1,originalsoutsideconstructedPzero,otherforms/globalAS4OPEN. n0originalclassification124retainedseparately;thisnewthree-parenttheoremdomainn!=-1,0,3.','resource_controls':'Everynewstage1mproducts/100degree/40000bit/100kterms,120smeaningfulstage/600swhole/2GiB. Newlargestmatrix9x5and15x5;no modularreconstruction.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_ALLCLOSED_RATIONAL_PARENT_H1_K4_AND_INTRINSIC_PLUS_I_THREE_PARENT_CLASSIFICATION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'rationalglobalK4certificate mismatch'
