#!/usr/bin/env python3
"""Allclosed rational-parent original AS -> constructed h1 top plane."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_linear_parent_after_threeL_all_closed_five_source import compute as source
from first_I_diagonal_linear_parent_n_u_original_Q_source import run as quadrics
from first_I_diagonal_linear_parent_n_u_Pf15_P_source import run as pfaffians
from first_I_diagonal_linear_parent_n_u_unit_quadric_frame import run as frame
from first_I_diagonal_linear_parent_aux_h_offplane_branches import run as branches
from first_I_diagonal_linear_parent_aux_h_P_nilpotence import run as nilpotence
PRIOR='certificates/first_I_diagonal_linear_parent_after_threeL_all_closed_split_five_SFW_unit_source.json.gz'
N1='certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz'
N1Q0='certificates/first_I_diagonal_n1_rational_parent_original_threeL_all_closed_and_t2_two_AS_exclusion.json.gz'
QUAD='certificates/first_I_diagonal_all_quadratic_parents_global_original_AS_constructed_K4_all_closed.json.gz'
PAIR='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'
CERT='certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_plane_all_closed.json.gz'
def compute():
 st=time.monotonic()
 for path in (PRIOR,N1,N1Q0,QUAD,PAIR):
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 s=source();assert s==archive(PRIOR);q=quadrics();p=pfaffians();f=frame(open_n1=True);b=branches();n=nilpotence();assert q['all225_original_Q_transformation_coefficients_exact'];assert f['rank']==6 and not f['actual_remaining_quadric_rows'];assert all(not any(r['actual_Q_branch_remainders'])for r in b['branches']);assert all(r['all_seven_P_square_coefficients_exact']for r in n['branches'])
 helpers=['code/first_I_diagonal_linear_parent_n_u_original_Q_source.py','code/first_I_diagonal_linear_parent_n_u_Pf15_P_source.py','code/first_I_diagonal_linear_parent_n_u_unit_quadric_frame.py','code/first_I_diagonal_linear_parent_aux_h_offplane_branches.py','code/first_I_diagonal_linear_parent_aux_h_P_nilpotence.py'];pins=[PRIOR,N1,N1Q0,QUAD,PAIR]+helpers
 out={'status':'ALL_CLOSED_RATIONAL_PARENT_ORIGINAL_AS_CONSTRUCTED_H1_TOPPLANE_RECOGNITION_COMPLETE','fresh_allclosed_source172':s,'fresh_actual_original15Q':q,'fresh_actual_Pf15_and_P':p,'fresh_original_Q_six_frame_outside_n1':f,'fresh_auxiliary_h_two_offplane_lines':b,'fresh_both_positive_P_square_Pf15_identities':n,'scope':'Original+i intrinsicratio+i rationalparent(A,C)=(1/u,(1-n)/u),n!=-1,0,3,regularu,originalPunitAS. ALLclosednincludingn1. Originaltopbelongsconstructedh1three-plane.','logical_bridge':'Fresh172givesALLclosedSFW/ell/mfive-sourcewithoutn1exclusion. Actual15Qaretransportedfromoriginaltopwithall225coefficientsback;actualPf15/PfromsameC. OutsideALREADYcompletedn1,unitrowops6frame+Smretargetgivebinaryell2-2(n-1)(u4+1)ell*m+4(n2*u4-2n*u4+u8-u4+1)m2. Onauxiliaryfiniteetalehcovern=h+h^-1+1,rootsell/m=2(h*u4+h^-1),2(h+h^-1*u4),differenceworkingunit. m0forcesell0;otherwiseSm/Wmmonicrowsgive2exactF,mlinecolumns,all6Qsubstitutionszero. Bothlines satisfyP^2=sum(actualPf15_i*phase2weight_i),all7phase6coefficientsnativeexact,onlybaseunitsandh2+1(completedn1)denominators. OriginalPunit/Pfzeroexcludesbothlines. n1,t2!=2 originalfullclassificationN1givesconstructedh1,hi,h-i;uniqueparentfromrank2nilpairingexcludestheotherphysicalquadraticparentsforrationalparent. n1,t2=2rationalparentASalreadyexcludedN1Q0. ThusALLclosedh1topplanerecognitionwithoutassumingconstructedmembership.','n1_glue_audit':'Originalfulln1classification retained/hashchecked,notfreshlyreexecuted. AtAS kerB_v isexactlytheparentplane(rank2 alternatingform),so normalizedparent(A,C)isunique. At n1 rational=(1/u,0),quadratic=(i/u,-(i+1)/u),(-i/u,-(1-i)/u)arepairwisedistinct. Fresh172literalh1planehasrationalparent;retained171constructedquadraticplanescarrythetwoquadraticparents. ThereforeN1classificationpointwithrationalparentmustbeh1. N1Q0removes t2=2 onlyonthisparent.','remaining':'GeneralrationalparentplaneTWO-CONICnecessity/h1K4membershipOPEN. AllquadraticparentsCOMPLETE171. Otherintrinsicratios,minus-i n1,Pzerooutsideconstructed,otherforms/globalAS4OPEN.','resource_controls':'Everynewnativearithmeticalstage1mproducts/100degree/40000bit/100kterms;120smeaningfulstage/600swhole/2GiB. No modularreconstruction.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_ALLCLOSED_RATIONAL_PARENT_CONSTRUCTED_H1_PLANE_RECOGNITION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'rationalglobalh1planecertificate mismatch'
