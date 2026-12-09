#!/usr/bin/env python3
"""Refine the entire V-zero AS bound to 302 using unexpanded eta151 and known unit content."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P import compute as compute201,CERT as BASE201
from first_I_diagonal_A_zero_V_zero_shared_c_den_square_finite_AS import shared_c_denominator_square,primitive_known_AS_unit_content
Z205='certificates/first_I_diagonal_A_zero_entire_VZ_zero_all_closed_ell_adic_coprime_finite_AS_bound_11460.json.gz'
O206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
CU203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
CERT='certificates/first_I_diagonal_A_zero_V_zero_shared_c_denominator_square_unexpanded_eta151_finite_302_exception_43588.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_shared_c_den_square_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute201();assert previous==archive(BASE201),'fresh201 full closed50/M/source/actualP and finite map mismatch'
    raw=shared_c_denominator_square(previous);refined=primitive_known_AS_unit_content(raw,previous);assert refined['primitive_unexpanded_eta_degree_bound']==151 and refined['entire_V_zero_normalized_AS_candidate_bound_both_u']==302
    for path in [Z205,O206,CU203]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    z=archive(Z205)['fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2'];o=archive(O206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound'];cu=archive(CU203)['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3']
    assert z['all_closed_proper_Z_zero_V_unit_normalized_AS_candidate_bound_both_u_per_Nak_sign']==10976
    assert o['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign']==16830
    assert cu['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480
    newVZ=10976+302;newEnvelope=16830+15480+newVZ;assert newVZ==11278 and newEnvelope==43588
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE201,Z205,O206,CU203,'code/verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P.py']+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_V_ZERO_ALL_CLOSED_SHARED_C_DENOMINATOR_SQUARE_REMOVED_UNEXPANDED_ETA151_FINITE302_GLOBAL_EXCEPTION43588_COMPLETE',
    'scope':'FirstIdiagonaloriginalmainPunitAS,A=0D=1,regularu,n!=-1,0,3,kappa=i*k,k2!=1,entireVzeroallC/allclosedcoefficients/bothuroots/negativeNak. Refines201normalizedV0bound484to302perNaksign;Z0Vunit10976retained=>entireclosedVZ11278;Cu15480/openbadleading16830retained=>entireA0finiteexceptionenvelope43588. OutsideenvelopeproperquadraticAScurveSTILLOPEN. NotASexistence/isoclasscounts/wholeV0empty/globalclassification.',
    'fresh201_full_all_closed_50_exclusions_M_adic_actual_Q_P_maps_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh_exact_ratio_m_over_c_shared_denominator_square_and_unexpanded_eta176_nonzero_degree_bound':raw,
    'fresh_primitive_known_AS_unit_content_eta151_nonzero_degree_bound':refined,
    'retained_proper_Z_zero_V_unit_normalized_AS_bound':10976,
    'refined_entire_V_zero_normalized_AS_bound_both_u_per_Nak_sign':302,
    'refined_entire_VZ_zero_normalized_AS_bound_both_u_per_Nak_sign':newVZ,
    'retained_C_equals_u_normalized_AS_bound':15480,
    'retained_open_bad_quadratic_leading_normalized_AS_bound':16830,
    'refined_entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign':newEnvelope,
    'logical_bridge':'201freshWHOLEincludes200actualpositivec-linearR/m-cbilinearH/c-mrationalmaps/baseM2c3necessity/nonzeroκ2witness,allU6/F18/Q6/Q20closedASexclusions. ThusALLV0AShasuniqueactualc/m/r/n/normalizedphase,alldenominatorpolesASempty;CuV0empty191/C0empty179retainedinside201. cphysicalASunit. Newe=m/cfractionEXACTnormalizednum30/den25;nativee*c=m,EN*CN=MNandED*CD=MDwithCnum32/Cden33,Mnum62/Mden58. OriginalbasehasM/csupporttotaldegrees0,2,3;actualm=e*cmonomialpullbackB(e,c,k)degreee2,c3/allcoefficientsandreversemapexact. OldetaformalclearMD^2*CD^3=(ED*CD)^2*CD^3=ED^2*CD^5. EveryoldtermCDexponent5-(Mpower+Cpower)=2+[3-newcPower]. HenceetaOLD=CD^2*etaNEWTERMFORMS,CD^2ASunitdegree66nativemultiplybackonly;NEITHEReta242NOReta176expanded. NewclearED^2*CD^3;everytermdegreei*30+(2-i)*25+j*32+(3-j)*33+k<=176. Actualκ2dennonzero,e*c=m,andbaseexactnonzero194bitretainedvalue;newclearedetaliteralnonzerorational=>NEWpolynomialnonzeroNOTASsampleproof. Thenactualunivariatecoefficientgroupsfactorednatively(maxinputκ33),allsevenη176termscommonASunitF25=qminus2*F4^2*(k-1)^3*B5^2. FactorpowersremovedFORMALLYbeforeanylargeproduct;everyreducedtermdegree<=151,η176=F25*η151. F25ASunitbyoldphysicalκgates,combinedCD2*F25actualdegree91nativechecked. Primitiveη151nonzeroatκ2=>atmost151closedκroots,uniquephysicalparams/phase*2u=>302allV0AS/sign. ClosedQ6/Q20alreadyASempty201soNOextraexceptionalQroots. Retained205Z0Vunit10976=>11278entireVZ;206openbadleading16830+203Cu15480+11278=>43588finiteexceptionenvelope,notwholeA0finiteAScount.',
    'retained_verification_scope':'Fresh201WHOLEequalfixedgold;newratio/fullmonomialpullback/MD=ED*CD andMN=EN*CN/termwiseunexpandedsharedsquare/degree176,allinputκfactorizations/commonunitF25/formaltermfactorcancellation/degree151/exactnonzerowitnessallnativechar0. 203/205/206finitecoverboundsretainedtheoremswithallpinnedhashes,nottheirwholeexecutionsagain. No151or176or242polynomialcoefficientreplayclaimed;noκ100capbypass. Oldbounds/proofs/goldsunchanged,newboundindependentresult.',
    'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Newratio7nativeproducts/maxactuale,c,k2,3,66/208bits;unitcontentallinputfactorizationsmaxκ33andexpandedcombinedunitfactorκ91within100;unexpandedcompositionbounds176/151areMATHEMATICALBOUNDS,notactualκ151/176polynomialcalculations. Exactκ2witnessusedonlytoprovenonzeroeta;allclosedAScountfromdegree/maptheorems,notκpointASregularity.',
    'remaining':'EntireV0finite302/VZfinite11278/globalA0finiteexception43588COMPLETE;V0ASrecognition/exclusion/isomorphism/L0finite9360/globalLunitcurve/otherparents/forms/globalAS4OPEN.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_V0_SHARED_C_DEN_SQUARE_ETA151_FINITE302_EXCEPTION43588',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'V0sharedcDenSquarefinite302 certificate mismatch'
