#!/usr/bin/env python3
"""ALLclosed original AS -> physical constructed plane, quadratic parents.

This is a characteristic-zero full-coefficient replay. No finite-field
membership or rational reconstruction is used in the new proof.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_global_real_Q_weighted_r_source import build
from first_I_diagonal_SFU_h_u_original_real_Q_source import run as quadrics
from first_I_diagonal_SFU_h_u_adapted_Pf15_P_source import run as pfaffians
from first_I_diagonal_h_u_unit_quadric_frame import run as unitframe
from first_I_diagonal_h_u_split_quadric_frame import run as splitframe
from first_I_diagonal_h_u_offplane_split_branches import run as branches
from first_I_diagonal_h_u_binary_P_nilpotence import run as nilpotence
CERT='certificates/first_I_diagonal_quadratic_parent_global_original_AS_constructed_plane_all_closed.json.gz'
PRIORS=[
 'certificates/first_I_diagonal_after_threeL_SFU_physical_h_u_all_closed_polynomial_five_source.json.gz',
 'certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz',
 'certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz',
 'certificates/first_I_diagonal_H_closed_original_AS_constructed_top_plane_recognition.json.gz',
 'certificates/first_I_diagonal_q0_closed_quadratic_parent_original_AS_constructed_K4_all_closed.json.gz']
def compute():
 st=time.monotonic()
 for path in PRIORS:
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 frozen='research_inputs/first_I_diagonal_global_real_Q30_and_Pf15_normalized_phase4_polynomial_source.json.gz';old=build();assert json.loads(json.dumps(clean(old)))==archive(frozen)['record']
 q=quadrics();pf=pfaffians();u=unitframe();s=splitframe();b=branches();n=nilpotence()
 assert q['all720_original_C_source_phase_alignment_coefficients_exact']and q['all450_original_Q_transport_coefficients_replayed_exact'];assert s['all90_positive_and_all450_reverse_coefficients_exact'];assert all(not any(r['actual_Q_branch_remainders'])for r in b['branches']);assert all(r['all_seven_P_square_coefficients_exact']for r in n['branches'])
 helpers=['code/first_I_diagonal_global_real_Q_weighted_r_source.py','code/first_I_diagonal_SFU_h_u_original_real_Q_source.py','code/first_I_diagonal_SFU_h_u_adapted_Pf15_P_source.py','code/first_I_diagonal_h_u_unit_quadric_frame.py','code/first_I_diagonal_h_u_split_quadric_frame.py','code/first_I_diagonal_h_u_offplane_split_branches.py','code/first_I_diagonal_h_u_binary_P_nilpotence.py'];pins=PRIORS+[frozen]+helpers
 out={'status':'ALL_CLOSED_ORIGINAL_AS_QUADRATIC_PARENT_PHYSICAL_CONSTRUCTED_PLANE_RECOGNITION_COMPLETE','fresh_actual_Q30_transport':q,'fresh_actual_Pf15_and_mainP':pf,'fresh_five_workingunit_pivots':u,'fresh_six_quadric_split_frame':s,'fresh_two_offplane_line_substitutions':b,'fresh_two_positive_P_square_Pf15_identities':n,'scope':'Original+i intrinsicratio+i quadraticparents,n!=-1,0,3,regularu,mainPunit,provedThreeL. ALLclosedh/u includingh2+1=0(n1),bothphysicalhrootsandbothucovervalues. OriginalAS topbelongsphysicalconstructed3plane.','logical_bridge':'OriginalJclosedQ30necessity165 andexactsource169give30necessaryquadrics. Fiveworkingunitpivotsplusexplicittwo-contentBezoutgiveequivalentsixframe,withbinary(m-kplus*ell)(m-kminus*ell),rootdifferenceunit. Ifell=0thenm=0. Ifell!=0onebinarybranchapplies;monicSell/UellgiveexactF,elllinecolumns. Onu4+1nonzero,bothbranches haveP^2=sum(weight_i*actualPf8_i),ALLsevenphase6coefficientsnativeexactandweightdenominatorsONLYphysicalworkingunitsandcompletedq0factoru4+1. OriginalAS Pf8zero/Punitcontradiction. q0u4+1zeroisalreadyALLclosedK4classified166. Thusell=m0atALLclosedvalueswithoutnewn1orL/Hexclusions.','remaining':'NecessityoftwoconicsandK4membershipatgeneralparametersstillOPEN. Generalrationalparent,otherintrinsicratios,Pzero,otherforms/globalAS4 OPEN.','resource_controls':'Eachnativearithmeticalstage1mproducts/100parameterdegree/40000bit/100kterms;120smeaningfulstage/600swhole/2GiB. Newproofusesnofinitefieldreconstruction.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_QUADRATIC_PARENT_CONSTRUCTED_PLANE_RECOGNITION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'globalconstructedplanecertificate mismatch'
