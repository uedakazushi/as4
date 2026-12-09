#!/usr/bin/env python3
"""Cover the open A0 AS curve by quadratic patches outside a finite leading boundary."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_open_M_adic_quadratic_finite_leading_boundary import Mpc_source,M_adic_sources,scaled_sources,LC_p_adic_constants,J_boundary,finite_bad_leading,monic_M3_and_five_conditional_M2_patches,scaled_and_original_five_leading_equivalence
BASE195='certificates/first_I_diagonal_A_zero_rc_plus_one_zero_all_closed_and_shared_square_resultant_curve.json.gz'
BASE203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
BASE205='certificates/first_I_diagonal_A_zero_entire_VZ_zero_all_closed_ell_adic_coprime_finite_AS_bound_11460.json.gz'
CERT='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_open_M_adic_quadratic_finite_leading_boundary','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 for path in [BASE195,BASE203,BASE205]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 assert archive(BASE203)['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3']['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480
 assert archive(BASE205)['fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2']['all_closed_entire_A_zero_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign']==11460
 S=Mpc_source(archive(BASE195));assert S['reference_M0_section_is_AS_unit']and len(S['source_texts'])==15;M=M_adic_sources(S);assert len(M['records'])==12;H=scaled_sources(M,S);E=scaled_and_original_five_leading_equivalence(M,H);L=LC_p_adic_constants(H);J=J_boundary(L);assert J['status']=='J_ZERO_HAS_NO_COMMON_M2_LEADING_ZERO';F=finite_bad_leading(L,J);P=monic_M3_and_five_conditional_M2_patches(S,M);assert F['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign']==16830 and F['entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign']==43770
 assert [r['actual_parameter_leading_text']for r in E['records']][0]==L['actual_reference_LC1_text'];assert len(P['patches'])==5
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE195,BASE203,BASE205]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_OPEN_A_ZERO_QUADRATIC_PATCHES_OUTSIDE_FINITE_LEADING_16830_AND_ENTIRE_FINITE_EXCEPTION_ENVELOPE_43770_COMPLETE',
 'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLclosedphysicalcoefficients/bothuroots/negativeNak. ProperopenVZunitfiveactualM2patchescoveroutsidefinitecommonleadingzero. BadleadingASenvelope<=16830normalizedphysicalcandidates/sign. Add205closedVZ0finite11460and203Cuendpointfinite15480=>explicitfiniteexceptionASenvelope<=43770/sign;outsideitproperopenVZhas<=2n/uniquenormalizedphaseperfixedu,C,k. RemainingcurveNOTfinite/ASclassified.',
 'fresh_all_actual_H3_and_14_small_necessities_P_in_M_p_c_units':S,
 'fresh_global_positive_M0_adic_quadratic_11_necessities_and_actual_P':M,
 'fresh_physical_h_M_over_p_and_s_c_over_p_unit_scaling':H,
 'fresh_all_five_original_and_scaled_leading_zero_equivalences':E,
 'fresh_conditional_J_unit_LC_p_adic_parameter_necessities':L,
 'fresh_J_zero_boundary_NO_common_quadratic_leading_zero':J,
 'fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound':F,
 'fresh_actual_global_reference_monic_M3_and_five_conditional_M2_patches':P,
 'logical_bridge':'195actualoriginalQ-Pphasebridge/193Munitanduniquephase/192K/194tqminus/195E/k0n1endpointsretained. UseactualH3=muNec4ASnecessarymonicn3LCphysicalV,notfirstsmalllinearNec. Freshm=M,p=rc,c coordinate n=(m+2p-2c-3pt)/t,r=p/c,all15Q/Psourceandworkingunitfactorimagesnative. ReferenceH3M0section=(p+1)*Z*k2*qminus2*Knum3upnumericASunitonproperopenVZ. PositiveM0subtraction/exactMunitdivisionmakesall11othernonzeroNec/Pm<=2,referenceactualM3retained. Scaleh=m/p,s=c/p=1/rASunits;fullunitmaps/premovalnative,referenceunitrecordcorrectedbeforegold. FiveNecindices1/11/2/5/6haveh2LC=p^e*Li(p,s,k),allpworkingunit. Freshfullleadingidentityp2*oldLC_m(c=p*s)=U*newLC_hwithUASunitNOh=>commonzeroequivalence/allpatchcovers. L1=p*A(s,k)+B(s,k),Bknownunits*J,J=s*k2+s*k-k+1. OnJ0,s=(k-1)/(k(k+1)),Bimage0,Aimage=4(k-1)2(k2+1)2/(3(k+1))ASunit,soL1=p*AASunitcannotvanish. HencebadleadingJunit. Bunitallowspositivep0subtraction/refL1/punitdivisionforotherfourLC=>pure(s,k)necessities. Firsttwo406/484terms,totals51/55,gcd1=>allclosedbadleading<=2805(s,k)pairsbyBezout. L1=0withp/Bunits=>A=-B/punitONBADLEADINGONLY,p=-B/Aunique. ActualglobalmonicM3<=3m,phaseunique,2uroots=>16830badleadingAScandidates. OffcommonleadingzeroatleastonefiveM2LCnonzero,eachactualmonicM2reconstruction/conditionalLCdenfactorsverified=>n<=2perfixedphysicalparameter. Old205closedVZ0finite11460and203Cuallclosedfinite15480glueALLCA0finiteexceptionenvelope43770;outsideitproperopenquadraticcover. NoquadraticLCunitclaimedglobally/onbadleading;nofalseASexclusionofthefiniteexceptions.',
 'retained_verification_scope':'AllnewMpc/Q-Pmaps/referenceM0ASunit/M-adic/fullhpsscaling/leadingequivalences/Jboundary/conditionalpregularization/twoexactparamgcd+totaldegrees/actualmonicM3/fiveconditionalM2coeffsfullchar0native. 195actualoriginalsourcebridge/oldworkinggates/phaseuniqueness/203Cu15480/205closedVZ11460byfixedtheorems/allpinnedhashes,notoldwholeexecutions. Fp1009LCunitfielddiscoveryandfailedboundedmatricesareNOTproof;QQκlift120sstopkept,noextension.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Mpc2679products/maxm,p,c,k5,12,9,22/23bits;M-adic386/max5,17,10,32/31bits;unit scaling113/max3,15,9,28/26bits;conditionalpLC192/maxs11/k44/32bits;Jboundary49/maxk44/32bits. Finitecounts16830/43770fromnative51/55coprimepolys+monic3,notexpandeddegree2805elimination. Noresourcecapbypass.',
 'remaining':'OpenproperASnecessarycurvequadraticoutsidefinitebadleading,NOTfiniteorASclassified. NeedASrecognition/exclusion/isomorphismofcurveandfinite43770envelope;otherparents/Omega/boundaries/forms/globalAS4OPEN.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ALL_CLOSED_A0_OPEN_QUADRATIC_PATCHES_FINITE_BAD_LEADING_16830_EXCEPTION_43770',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'openA0quadraticfinitebadleading16830exception43770 certificate mismatch'
