#!/usr/bin/env python3
"""Exact allclosed SFU+ell/m coordinate/source theorem;no recognitionclaim."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_after_threeL_SFU_unit_coordinates import run
PRIOR='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
JREAL='certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz'
TARGET='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz'
CERT='certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz'
def compute():
 st=time.monotonic()
 for obj in[archive(PRIOR),archive(JREAL),archive(TARGET)]:
  for p,h in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 r=run();assert r['all50_inverse_entries_both_y_components_exact']and r['all1440_original_C_inverse_real_y_coefficients_exact']and r['actual_norm_factorization_polynomial_identity_verified'];assert r['actual_source_r_s_degree_profile']==[[6,7],[6,9],[4,7],[6,10],[5,9]];assert not r['actual_unit_norm_denominator_factors'];assert dict(r['actual_unit_norm_numerator_factors'])=={'s + 1':2,'s':4,'r^2*s - 1':14,'s - 1':26};pins=[PRIOR,JREAL,TARGET,'code/first_I_diagonal_after_threeL_SFU_unit_coordinates.py'];out={'status':'ALL_CLOSED_AFTER_ORIGINAL_THREEL_SFU_ELL_M_UNIT_COORDINATES_AND_ORIGINAL_C_SOURCE_COMPLETE','scope':'Characteristic0,originalfirstI diagonal n!=-1,0,3,regularu,scalar+i,intrinsicratio+i,quadraticparent,afterprovedThreeL. ALLregularclosedparametersincludingn1. Coordinateseta=(originaltop4,originaltop5,t*originaltop5-originaltop6,ell,m)giveglobalunit5frame;rank3constructedplane iffeta3=eta4=0. KnownbaseunitcolumnrescalingsyieldsourceCpoly withr/sprofiles6/7,6/9,4/7,6/10,5/9. No AS=>plane orK4exhaustionassumption.','fresh_exact_coordinate_unit_and_source_inverse':r,'logical_bridge':'Actualtopmapfrom165Jproofandconstant48source163gives5matrixM;its3x3SFUblockexactlymatches953productconstructedconictargetinput. FullM*Minv=Minv*M=Icheckedall50entries/BOTHycoefficients. NormdetM=c*s4*(s+1)^2*(r2s-1)^14*(s-1)^26,cnonzeroQQconstant;exactconstantencodedandfactorizationmultipliedback. Allfactorsareoriginalworkingunits,soframevalidALLclosed,no n1/newminorgate. Original12x12Cfivebasis transformsbyMinv andONLYactualworkingunitcolumnscalars;ALL1440 original C inversecoefficientsreplayedwithy2=s. Newphasecoordinatesareydependent,sooriginal30realQmustbetransformedasFULL equations;no unsupportednewsplitting oftheirnewycoefficients.','remaining':'GlobalquadraticoriginalAS=>ell/mzeroandgeneralplaneconicsnecessitystillOPENoffcompletedL/H/q0strata. 16Fp31profiles/481bits failedrationalreconstruction,not adopted. Otherparents/ratios/globalAS4OPEN. Thisisstructuralallclosedunitcoordinatelemma,notcompleteclassification.','resource_controls':'Native100paramdegree/40000bit/100kterms/1mproducts;120smeaningfulstage/600scombined/2GiB. No discardedmodularfieldcomputation promotedtoproof.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_SFU_UNIT_COORDINATES_ORIGINAL_C_SOURCE','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'SFUunitcoordinatecertificate mismatch'
