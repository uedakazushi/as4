#!/usr/bin/env python3
"""Global ALLclosed quadratic-parent original AS <=> constructed K4 Punit.
Replays the original-to-plane proof and a new literal positive conic identity.
Retains proved constructed sufficiency/Koszul/full-isomorphism results.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_quadratic_parent_global_constructed_plane_recognition import compute as plane
from first_I_diagonal_h_u_plane_conic_source import run as source
from first_I_diagonal_h_u_plane_Pf_conic_quotients import run as quotients
from first_I_diagonal_h_u_plane_quotient_quadric_frame import run as frame
from first_I_diagonal_h_u_plane_small_P_membership import run as reduceP
from first_I_diagonal_h_u_plane_monic_spair_P import run as spairs
from first_I_diagonal_h_u_plane_positive_P_conic_identity import run as positive
PLANE='certificates/first_I_diagonal_quadratic_parent_global_original_AS_constructed_plane_all_closed.json.gz'
SUFF='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'
TARGET='certificates/first_I_diagonal_generic_original_exhaustion.json.gz'
CERT='certificates/first_I_diagonal_all_quadratic_parents_global_original_AS_constructed_K4_all_closed.json.gz'
def compute():
 st=time.monotonic()
 for path in [PLANE,SUFF,TARGET]:
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 p=plane();assert p==archive(PLANE);s=source();q=quotients();f=frame();r=reduceP();b=spairs();v=positive()
 assert not s['actual_reduced_conic_targets'][0];assert q['all135_phase4_quotient_coefficients_replayed_exact'];assert b['successful_candidate']is not None;assert v['all21_phase5_positive_identity_coefficients_exact']and v['all12_original_two_conic_coefficients_exact']and v['all_final_denominators_base_workingunits_only']and v['no_h2_plus1_or_L_H_q0_inverse_required']
 helpers=['code/first_I_diagonal_h_u_plane_conic_source.py','code/first_I_diagonal_h_u_plane_Pf_conic_quotients.py','code/first_I_diagonal_h_u_plane_quotient_quadric_frame.py','code/first_I_diagonal_h_u_plane_small_P_membership.py','code/first_I_diagonal_h_u_plane_monic_spair_P.py','code/first_I_diagonal_h_u_plane_positive_P_conic_identity.py'];pins=[PLANE,SUFF,TARGET]+helpers
 out={'status':'ALL_CLOSED_ALL_QUADRATIC_PARENTS_ORIGINAL_AS_IFF_PHYSICAL_CONSTRUCTED_K4_INDIVIDUAL_P_UNIT_CLASSIFICATION_COMPLETE','fresh_original_allclosed_plane_recognition':p,'fresh_physical_original_SFU_two_conic_source':s,'fresh_actual_fifteen_Pf_second_conic_quotients':q,'fresh_small_quotient_quadric_frame':f,'fresh_actual_mainP_monic_reduction':r,'fresh_cubic_S_pair_positive_P_identity':b,'fresh_full21_coefficient_positive_P_conic_identity':v,'scope':'Original+i intrinsicratio+i quadraticparents h2-(n-1)h+1=0,(A,C)=(h/u,-(h+1)/u),n!=-1,0,3,regularu,mainPunit. ALLclosedcoefficientsincludingn1,bothphysicalhrootsandbothucovervalues. OriginalASpointsexactlyphysicalhconstructedK4individualPunitpoints.','logical_bridge':'Fresh170provesoriginalAS=>physicalconstructedtopplaneALLclosed. ActualSFUphaseunitmultipliers169transportliteral135polefreeconics. Firstconicisbaseunit*originalmonicQ. FifteenactualPf8restrictedplanearesecondconic*quadraticmodQwithALL135coefficientsreplayed. Threeunitquotientquadricsandtwo2componentcubicSpairremaindersyieldPpositiveidentity;temporaryfunctionfieldminorinversesareNOTadoptedunits. ExpandedliteralidentityP_normalized*T_normalized=Q*cubicweight+sum15actualPf_i*linearweight_i hasALL21coefficientsnativeexactandFINALdenominatorsONLYphysicalbaseunits,NOh2+1/L/H/q0inverse. OriginalPunitandQ/Pfzero=>bothliteralconstructedconicszero atALLclosedvalues. Fullfive-source/topinverse163/169identifiesoriginaltensorwithconstructedphysicalK4. Retained134givesconverseindividualPunitAS,Koszul,fullG(rho)/Jgradedisomorphisms,AutGm/no nonidentityunipotentsatALLspecialvalues.','verification_scope':'Freshoriginalnecessityandconicidentities. Retained134constructedASsufficiency/Koszul/isomorphismcertificatesarehashchecked;notclaimedfreshreexecutionofall134computations. 170q0glueisretainedanditsoriginal-to-planeproofisfreshlyreplayed.','remaining':'GENERALRATIONALPARENTrecognitionandotherintrinsicratios,minus-i n1,constructedoutsidePzerooriginals,otherforms/globalAS4OPEN. ThiscompletesALLquadraticparentrecognitiononly,notentire+i parentatlasorAS4.','resource_controls':'Eachnewnativearithmeticalstage1mproducts/100degree/40000bit/100kterms;120smeaningfulstage/600swhole/2GiB. Largestnewfieldmatrix9x5with9x9rowweights,finalmonicframe15x5;no modularreconstruction.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_ALL_QUADRATIC_PARENTS_GLOBAL_ORIGINAL_AS_K4_CLASSIFICATION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'globalquadraticK4certificate mismatch'
