#!/usr/bin/env python3
"""Exclude every closed C=u,Z=0 original-AS point by a positive k^36 actual-P identity."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_Z_zero_M_quadratic_positive_P import INPUT,parameter_norm_minors,M_source,Z_source,four_module,positive
MODULE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
PARAM='certificates/first_I_diagonal_C_equals_u_generic_support_and_closed_V_finite_bound_all_closed.json.gz'
V0='certificates/first_I_diagonal_C_equals_u_V_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
K0='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
QM='certificates/first_I_diagonal_C_equals_u_k_square_minus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
QP='certificates/first_I_diagonal_C_equals_u_k_square_plus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_Z_zero_M_quadratic_positive_k36_P_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_Z_zero_M_quadratic_positive_P','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));paths=[MODULE,PARAM,V0,N1,K0,QM,QP]
 for path in paths:
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 module=archive(MODULE)['fresh_essential_quadratic_algebra_and_module'];norm=parameter_norm_minors(module);assert json.loads(json.dumps(clean(norm)))==archive(PARAM)['fresh_parameter_only_norm_and_minors'],'fresh originalnorm/minors/P mismatch'
 M=M_source(norm);assert M['all_actual_M_coordinate_and_Q_P_unit_multiplybacks_exact']and M['all_actual_z_linear_coefficient_M_unit_coefficients_exact']
 Z=Z_source(M);assert Z['status']=='ALL_CU_Z_ZERO_M_UNIT_SOURCE_COEFFICIENTS_EXACT';four=four_module(Z,M);assert four['status']=='ALL_CU_Z0_FOUR_COEFFICIENT_VECTORS_EXACT'and len(four['records'])==17
 pos=positive(four,archive(INPUT));assert pos['all_full_char_zero_positive_P_coefficients_exact']and pos['actual_k_unit_power']==36
 assert time.monotonic()-st<600;signal.alarm(0);pins=paths+[INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_Z_ZERO_ORIGINAL_AS_EXCLUDED_BY_POSITIVE_K36_ACTUAL_P_IDENTITY_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,C=u,ALLclosedcoefficientvalues. Z_u=2r2k2+r(k2+3)-k2-1=0 hasNOoriginalAS;bothuroots/negativeNakretained. HenceZ_uASunitthroughoutremainingCuVunitDelta0curve. EntireCuASrecognition/exclusion/otherparents/forms/globalAS4OPEN.',
 'fresh_actual_quadratic_module_norm_sixteen_minors_and_P_unit_target':norm,
 'fresh_actual_M_coordinate_17_necessities_and_P_unit_source':M,
 'fresh_all_closed_Z_quadratic_division_and_M_unit_reduction':Z,
 'fresh_derived_global_M_quadratic_LC_unit_and_four_coefficient_module':four,
 'fresh_full_char_zero_positive_k36_actual_P_identity':pos,
 'logical_bridge':'Retained184actualquadraticphasealgebra32generators+actualprincipalPtarget/fulloriginalQ-Pbridge. Freshnormand16pairminors+actualβP0-αP1targetcomputedwithoutnewinverses,cleanliteralequals190gold. Retained175n1/177k0ASemptyand180-189CuK/J/H/L/M/t/qminus/C3/qplusunitgatesvia184/190andQM/QPpins,191ALLCuV0empty=>Vunit. m=t(n+3r)-2(r-1)physicalMunit,fulln=(m+2(r-1)-3rt)/tmapandall18Q/Ppullbacks/unitmultipliersfresh. Actualzlinearβ=-r*m/2verifiedfresh=>actualparameterPtargetunitonAS. ClosedZ_uquadraticinrhasLC2k2ASunit;fulllongdivisionall17necessities/PandALLquotientmultiplybacks,thenONLYworkingunitcontentsremoved=>rdegree<=1andactualnormM2. Noassumedgenericrrootorforeignκpole. DerivedLCunitALLclosedZ0: preZnormM3LCworkingunitfromr/t/V; exactZcongruenceLCpre*(unitScale*m)-LCnew=Z*quotient/workingden. unitScale*mcontainsnoM,allfactorsworkingunits,soLCnewASunitatALLclosedpoints;itsfactorsdeclaredunitonlyafterfullcongruence. ActualglobalmonicM2valid. FouractualNecindices13/12/8/11andtrueactions1,m,r,mrreducedbyM2andZquadraticwithallpositivequotients/fullmultiplybacks. MonomialMactionisreducedBEFOREnormalizingunitM(nofalsemoduleclosure). All16NecvectorsandactualPunitremainbasis1,r,m,mrwithworkingunitdenominators. Fixed16polynomialκweights,NOκpoles: FULLQQ[m,r,k]identity sumwiVi=k36*Tunitreplayedallcoeffs. kASunitby177=>nonzeroRHS/zeroLHScontradictionallclosedCuZ0. BothurootsandnegativeNakGaussianconjugationpreserved.',
 'retained_verification_scope':'184actualoriginalQ/Pquadraticmodulebridgeand180-189unitgates/191V0empty/175n1/177k0retainedliteralarchives/allpinnedhashes,notoldwholeexecutions. Freshentirenorm16minors/Puniteliminationmatches190;allM/Zmaps/βunit/derivedmonicLC/allfourcoefficientmoduleandκ36Pidentityfullyreplayedchar0. Nocharp/finitepointsusedintheproof;rank285Dixononlydiscovery,literalweightsindependentnative.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Freshnorm222products;Mmap505+βcheck/maxm,r,k8,25,36/39bits. AllZmaps2706products/max8,25,69/62bits. Fourmodule728products/max5,5,82/70bits. Positivefullpolynomial17products/max1,4,100EXACT/1270bits. GenericQQκsmallfieldweightsmax166REJECTED;unit1matrixnocandidateNOTnonmembership. ActualPκ36weightsderived400x620rank285Dixon/fullallfourrowsbutproofusesindependentnativefullpolynomialreplay.',
 'remaining':'CuZ0originalASemptyCOMPLETE;remainingCuASliesV*ZunitandDelta0curvefrom190,stillrequiresfullASexclusionorrecognition/isomorphism. ProperA0V0finite484201/properZ0/openVZ/otherparents/Omega/boundaries/forms/globalAS4OPEN. NewCuZunitmakestheM0sectionnormaunitandmayunlockwholeCuM-adicregularization;notyetproved.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_CU_Z_ZERO_ORIGINAL_AS_POSITIVE_K36_P_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosedCuZ0positiveκ36P ASexclusion certificate mismatch'
