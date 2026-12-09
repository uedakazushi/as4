#!/usr/bin/env python3
"""All closed proper L-zero AS candidates: X3/H2 empty boundaries and bound 9360."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_qplus_global_AS_exclusion import compute as compute208,CERT as BASE208
from verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique import compute as compute193,CERT as BASE193
from verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge import compute as compute194,CERT as BASE194
from first_I_diagonal_A_zero_proper_L_zero_finite_AS import INPUT,global_P_phase,positive_blowup,L_zero_source,X3_input,X3_closed_source,X3_positive,c_cubic_module,primitive_plane_minors,H2_p_source,H2_p2_c3_module,H2_all_closed_AS_exclusion
CUL='certificates/first_I_diagonal_C_equals_u_L_zero_original_AS_exclusion_and_remaining_beta_pair_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_L_zero_all_closed_X3_H2_AS_exclusions_and_finite_bound_9360.json.gz'
HELPERS=['first_I_diagonal_A_zero_proper_L_zero_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    previous=compute208();assert previous==archive(BASE208),'fresh208 full global qplus/C3 gates mismatch'
    old193=compute193();assert old193==archive(BASE193),'fresh193 actual three-phase source/unique phase mismatch'
    old194=compute194();assert old194==archive(BASE194),'fresh194 actual principal P bridge mismatch'
    for path in [CUL,C0]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    fixed=archive(INPUT)
    P=global_P_phase(old193['fresh_both_root_r_c_descent'],old194['fresh_actual_proper_parameter_P_unit_bridge'])
    assert P['status']=='ALL_FIFTEEN_GLOBAL_P_UNIT_PHASE_QUADRICS_NATIVE_PASS'
    B=positive_blowup(P);assert B['rank']==3 and B['pivots']==[1,3,4]
    L=L_zero_source(B,P);F=X3_input(L);X=X3_closed_source(F);XP=X3_positive(X,fixed,F)
    C=c_cubic_module(L);M=primitive_plane_minors(C);H=H2_p_source(L);HC=H2_p2_c3_module(H);HP=H2_all_closed_AS_exclusion(HC)
    assert HP['status']=='ALL_CLOSED_PROPER_L0_H2_ZERO_ORIGINAL_AS_EXCLUDED'
    assert M['parameter_pair_bound']==1560 and M['normalized_AS_both_u_per_sign_bound_ON_H2_UNIT']==9360
    assert time.monotonic()-st<600;signal.alarm(0)
    pins=[BASE208,BASE193,BASE194,CUL,C0,INPUT,'code/verify_first_I_diagonal_A_zero_qplus_global_AS_exclusion.py','code/verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique.py','code/verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge.py']+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_A_ZERO_L_ZERO_ALL_CLOSED_X3_AND_H2_ORIGINAL_AS_EXCLUSIONS_AND_FINITE_BOUND_9360_COMPLETE',
    'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC,ALLclosedphysicalparameters/bothuroots/negativeNak. OnL=n*r*c+r2*c2-r*c+1=0,normalizedAScandidates<=9360perNaksign. X3=k3+k2+2k+1andH2=2p2k(k+1)+(p-1)(k2+k+1)ASunitsONLYonproperL0. NOTwholeL0ASempty/NOTglobalX3orH2units/NOTisoclasscount.',
    'fresh208_full_global_gates_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh193_full_actual_phase_and_unique_phase_sha256':hashlib.sha256(json.dumps(old193,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh194_full_actual_P_bridge_sha256':hashlib.sha256(json.dumps(old194,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh_actual_P_unit_homogeneous_phase_and_original_fifteen_quadrics':P,
    'fresh_positive_original_fifteen_Q_blowup_rank_three_unit_frame':B,
    'fresh_proper_L_zero_all_workingunit_images_thirteen_necessities_actual_P_unit_target':L,
    'fresh_all_three_X3_closed_field_original_scalar_sources':X,
    'fresh_all_three_X3_closed_full_polynomial_positive_actual_P_identity':XP,
    'fresh_global_ON_L_zero_monic_c3_and_true_c_actions_parameter_module':C,
    'fresh_primitive_exterior_minors_H2_fifth_power_coprime_plane_cofactors':M,
    'fresh_H2_zero_monic_p2_all_actual_necessities_and_P_source':H,
    'fresh_H2_zero_actual_p2_c3_six_coefficient_module':HC,
    'fresh_H2_zero_two_positive_P_annihilators_and_Bezout_all_closed_AS_exclusion':HP,
    'all_closed_parameter_pair_bound':1560,
    'all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign':9360,
    'logical_bridge':'208globalqplus=>194actualPthreephasecoefficientPGunit. Theta=(PS*S+PG*G+PB*bhat)/PGASunit;invertiblehomogeneousG=Theta-aa*S-bb*bhat. FifteenoriginalQall90coeffs/unitdenverified;Theta2identicallyzero. Theta=1,S=zB,B=bhat/ThetaASunit givesbasis[Bz2,Bz,B,z,1],positiveunitRREFpivots1,3,4. L0:p=rc,n=(p-p2-1)/p,r=p/c,allworkingunitimages;allBz2coeffs=0. z=-beta,1+B*C2=0=>C2ASunit, z*C2-C1=0plus12residualnecessarypolynomials. ActualPunitTisC2numeratorafterONLYknownunitcontents. F0monicc3LC4p2*k*(k-1)*(k+1)*X3. X3all3closedrootsFULLchar0scalarfieldquotients/scalarinverseandfixed13weights(sumonly6nonzero)sumwiVi-D*T=X3Q,workingunitD=>ASempty;thereforeX3unitONL0. Monicc3reduces13necessities/truec,c2actions/Ptobasis1,c,c2. Two-rowexteriorproductnative/unitcontentnormalizationBEFOREthirdrowpreserveshonestdeterminantvanishing;noexpansionofstoppedk102determinant. Lowrows7/2andthird7c/4giveprimitiveH2^5*f40,H2^5*g39,fullmultiplybackandgcd(f,g)=1. H2zero:monicp2leading2k(k+1)unit;H2=Bp2+(p-1)A=>A=k2+k+1unitONH2, (p-1)inverse=-(B(p+1)+A)/BmodH2. Referencec3monicwithoutunknownpole;allactualsources/Pandtruepactionstobasis1,c,c2,p,pc,pc2. TwoactualPpolynomialidentitiesfromsource7/p7and2/p2giveann34*T andann45*T;fullsixcomponentsandfullnativepolynomialsverified. UnknownannNOTassumedunit;pureκann34/ann45gcd1withfullpositiveBezout=>H2zeroASemptyALLκ. HenceH2unitONL0, f40=g39=0allAS:coprimeplanecurves<=1560pairs. GlobalONL0monicc3<=3c, nfixed,p/cdeterminesr,193phaseunique,2uroots=>9360perNaksign. CuL0empty183,C0L=1 glueALLC;negativeNakGaussianconjugation. NoASsufficiency/isoclass/globalcompletionclaim.',
    'retained_verification_scope':'Fresh208WHOLE+193WHOLE+194WHOLEequalsoldfixedgold;newactualphase/L0/X3closedpositiveP/c3module/primitivewedge/H2p2c3/twoPann/fullBezoutallchar0native. CuL0183/C0179retainedtheorem/allpinnedhashes,notoldwholeexecutions. X3Dixon813x1953rank759discoveryseparatefromfixedpolynomialweightsreplay. Failedboundedprofiles/120sstopsnotusedasproof.',
    'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms/matrix2m. Newphase741products/max4,18,10,12;positiveframe1489/max4,15,8,15;L0inclactualP5713/max16,11,15;X3source172/max0,11,8,15andfullfixedP15/max0,20,12,6/1348bits;c3module840/max22,8,66;primitivewedge+cofactors138/max32,0,80;H2source1248/max11,8,30;sixmodule709/max2,7,61;positiveannowner7/2each107/maxk81/92;Bezout2/maxk78/858bits. Noκ102expansion/noeta242expansion/noresourcegateextension.',
    'remaining':'EntireL0normalizedASfinite<=9360perNaksignCOMPLETE;actualfinitecandidateASrecognition/exclusion/isomorphismNOTproved. RestLunitproperAScurve/finite43770envelope/otherparents/forms/globalAS4OPEN.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_A0_L_ZERO_ALL_CLOSED_FINITE_AS_9360',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireL0allclosedfinite9360 certificate mismatch'
