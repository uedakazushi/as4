#!/usr/bin/env python3
"""Bound the entire all-closed A0 VZ=0 AS boundary by 11460 candidates."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_W_all_closed_AS_exclusion import compute as compute204,CERT as BASE204
from first_I_diagonal_A_zero_Z_zero_ell_adic_coprime_finite_AS import ell_adic_sources,two_coprime_minors_and_monic_reference
V0='certificates/first_I_diagonal_A_zero_V_zero_50_closed_AS_exclusions_M_adic_actual_parameter_P_unit_and_finite_484.json.gz'
CUZ='certificates/first_I_diagonal_C_equals_u_Z_zero_M_quadratic_positive_k36_P_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_VZ_zero_all_closed_ell_adic_coprime_finite_AS_bound_11460.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_ell_adic_coprime_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute204();assert previous==archive(BASE204),'fresh204actualWcurveexclusion mismatch'
 for path in [V0,CUZ,C0]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 assert archive(V0)['remaining_normalized_AS_candidate_bound_both_u_per_Nak_sign']==484
 E=ell_adic_sources(previous['fresh_actual_ell_unit_coordinate_15_necessities_and_P_source'],previous['fresh_W_leading_quartic_all_four_closed_parameter_source']);assert E['status']=='ALL_PROPER_Z_VW_UNIT_ELL_ADIC_LINEAR_SOURCES_NATIVE_PASS'and len(E['records'])==12
 M=two_coprime_minors_and_monic_reference(E);assert M['all_closed_entire_A_zero_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign']==11460
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE204,V0,CUZ,C0,'code/verify_first_I_diagonal_A_zero_Z_zero_W_all_closed_AS_exclusion.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ENTIRE_A_ZERO_ALL_CLOSED_VZ_ZERO_ORIGINAL_AS_NORMALIZED_CANDIDATES_FINITE_BOUND_11460_PER_NAK_SIGN_COMPLETE',
 'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC,ALLclosedphysicalcoefficients/bothuroots/negativeNak. EntireclosedV*Z=0ASnecessarysetfinite<=11460normalizedphysicalcandidatesperNaksign. ProperZ0Vunitpart<=10976from<=2744(p,k)pairsand2ell/uniquephase/2uroots,wholeA0V0part<=484retained201. NoASexistence/sufficiency/isoclassidentification/globalAS4completion.',
 'fresh204_full_W_curve_positive_k8_P_exclusion_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_global_VW_unit_ell_adic_11_necessities_and_actual_P_unit':E,
 'fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2':M,
 'retained_entire_V_zero_normalized_AS_candidate_bound':484,
 'logical_bridge':'Fresh204fulloriginal196Zsource/ellcoordinate/J4fourconjugatesASexclusion/Wp2quotients/derivedLCunit/monicell1minimalprefix/truepactions/k8Ppositiveidentityequalsfixedgold. HenceonproperZ0VunitWASunit. Referenceell2normQ0bar(ell0)onlyoldworkingunits*W,thereforeASunit. Foreach11othernonzeroactualNecandactualPtargetpositiveF->(F-F(0)/barQ0*Q0)/ellwithknownworkingunitdenominators/fullquotientmultiplybacks=>ell<=1;referenceell2retained. LowNec1/11/2coefficientrowsannihilate(1,ell). Tworaw2minors(1,11)/(1,2)fullyreplayed/unitcontentsremoved=>QQ[p,k]primitiveNec560/725terms,degrees(p,k)17/32and19/37,total49/56,gcd1. Allclosedcommonzerofinite<=2744byBezout. Actualreferenceell2LCASunitfromphysicalVZunit/allmoniccoefficientsandreconstructionexact=><=2ellperpair. r=2p2/D,c=D/(2p),n=(ell+p-1)/p-punique,normalizedphaseunique193=>2744*2*2uroots=10976. Retained201entireA0V0finite484coversZVintersectionaswell. CuZ0ASempty202/CuV0ASempty191already201/C0empty179=>ALLCclosedVZ0ASsetfinite<=10976+484=11460perNaksign. Nou-rootselection/genericcoefficienthypothesis/foreignpoleinverse.',
 'retained_verification_scope':'Fresh204wholechainandnewell-adicall12rows/twoactualplaneNec/fullASunitcontents/gcd/actualreferenceell2monicnativechar0. Old201V0finite484all50closedexclusions/unexpandedeta242nonzero/phaseuniqueness,202CuZ0empty/179C0emptybyfixedtheorems/allpinnedhashes,notoldwholeexecutions. Nocharpsampleorhighdegreeexpandedeliminationintheproof.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Newell-adic375products/maxell,p,k4,24,44/46bits. Twoactualminorsandmonicreferencefullynativewithin100;Bezout49*56isstandardalgebraicdegreebound,notexpansionof2744degreepolynomial.',
 'remaining':'EntireA0closedVZ0ASnecessarysetfinite11460COMPLETE,CuendpointASfinite15480203retained. ProperopenVZunitcurve/fullfiniteASrecognitionorexclusion/isomorphism/otherparents/Omega/boundaries/forms/globalAS4OPEN. Newproperopenp=rc,c,McoordinatesandM0sectiononlyWIPnotproofhere.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ENTIRE_A0_ALL_CLOSED_VZ0_FINITE_AS_BOUND_11460',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireA0allclosedVZ0ell-adicfinite11460 certificate mismatch'
