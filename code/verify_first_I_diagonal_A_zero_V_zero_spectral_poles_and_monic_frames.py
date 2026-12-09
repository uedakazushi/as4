#!/usr/bin/env python3
"""All-closed V-zero AS exclusions at two spectral poles and global monic N frames."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_closed_V_Z_curve_sources import V_zero_source
from first_I_diagonal_A_zero_V_zero_spectral_sources_and_monic_frames import full_source,candidate_polynomials,reduced_P,third_source,D3_source,monic_frames
from first_I_diagonal_A_zero_V_zero_spectral_positive_P import run,INPUT
BASE='certificates/first_I_diagonal_A_zero_rc_plus_one_zero_all_closed_and_shared_square_resultant_curve.json.gz'
CURVE='certificates/first_I_diagonal_A_zero_all_closed_normalized_necessary_curve.json.gz'
CU='certificates/first_I_diagonal_C_equals_u_V_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_V_zero_spectral_poles_AS_exclusion_and_global_monic_N_frames_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_spectral_sources_and_monic_frames','first_I_diagonal_A_zero_V_zero_spectral_positive_P','first_I_diagonal_A_zero_closed_V_Z_curve_sources','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path in(BASE,CURVE,CU,C0):
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 physical=V_zero_source(base);assert physical['all_V_zero_and_physical_n_boundary_M_K_E_images_exact']
 full=full_source(base);assert full['all_N_shift_and_inverse_coefficients_exact']and full['all_r_synthetic_and_unit_coefficients_exact']
 reduced=reduced_P(full);assert reduced['all_actual_P_minus_Q_factor_coefficients_exact']
 third=third_source(candidate_polynomials(full));cubic=D3_source(reduced);fixed=archive(INPUT)
 tp=run('third',third,fixed);dp=run('D3',cubic,fixed)
 assert tp['all_char_zero_positive_P_coefficients_exact']and dp['all_char_zero_positive_P_coefficients_exact']
 monic=monic_frames(full);assert monic['all_leading_Bezout_and_monic_polynomial_coefficients_exact']and monic['all_coefficient_denominators_declared_V_zero_units']
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE,CURVE,CU,C0,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_V_ZERO_TWO_SPECTRAL_POLES_ORIGINAL_AS_EXCLUDED_AND_GLOBAL_MONIC_N3_N4_NECESSARY_FRAMES_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,V0,ALLC/allclosedcoefficientvalues. AS=>3k-1 and D3=k3+k2+k+3 nonzero ONV0. RemainingproperV0 has global monicN3 and monicN4 necessary equations with purek workingunit denominators. <=3 N roots per c/k, <=6 normalized physical phase/parameter candidates including bothuroots perNaksign. Not isomorphism classes; V0AS recognition/exclusion and globalAS4OPEN.',
 'fresh_retained_closed_V_physical_unit_bridge':physical,'fresh_all_sixteen_actual_closed_V_parameter_and_P_sources':full,
 'fresh_actual_P_unit_reduction_to_377_term_N_cubic':reduced,
 'fresh_k_one_third_all_N_c_source':third,'fresh_D3_all_three_conjugates_N_c_source':cubic,
 'fresh_k_one_third_positive_actual_P_identity':tp,'fresh_D3_positive_actual_P_identity':dp,
 'fresh_global_positive_monic_N3_and_N4_frames':monic,
 'logical_bridge':'195literalactualnecessaryQ/Punitbridge and196allclosedphysicalV0unitmapsretained/fresh. All16sources undergoN=n+rcshift/inverseshiftandfullr=B/A syntheticdivisionmultiplybacks;AunitderivedONV0only. P512-numeric*Q5=(t*F4/12)*H377;F4unitfromphysicalr-1=(B-A)/A=t*F4/A,soH377unitonAS. k=1/3 givesr37/12,allworkingn/M/Eunitschecked;fixedpolynomialweightspositivelyexpressactualPunitT in15necessarysourcesoverQQ[N,c]. D3irreduciblecubic:sourceandPtargetallminpolyquotientsmultiplyback;Ainv/r/n/Mmapschecked;fixedweightsdegree<3 in k multiplyandreducewithallquotientmultiplybacks,expressHtargetin15necessarysourcesoverQQ[k]/D3[N,c],includingall3conjugates. Bothpowers0,noextraN/c/kpoles. ThusASimpliesbothκfactorsunitONV0. CuV0empty191/C0empty179gluewholeA0V0poles. LeadingN2/N3coefficientsc-linear;det(g1*f0-g0*f1) purek hasonlyphysicalworkingfactorsandD3. Explicitweights-f1/delta,g1/delta satisfyw0LC2+w1LC3=1;H3=w0*N*Q0+w1*Q1monicallremainingc/k. ActualQ11N4leadingcoefficienthasonlyphysicalworkingfactorsand3k-1,soactualmonicN4alsovalid. Allrationalcoefficientsdenominatorspurekanddeclaredunits;no c-dependentleadingfactorinverted. NegativeNakGaussianconjugate.',
 'retained_verification_scope':'195actualoriginalQ/Pbridge,196globalnecessarycurve,191CuV0empty,179C0empty retainedliteralarchives/allpinnedhashes,notoldwholeexecutions. FreshphysicalV0maps,full16Q/Ppullbacks,new377termactualPunitbridge,bothclosedfullpositiveidentities,positiveleadingBezoutandallmoniccoefficients.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. FullV0map1167products/maxN,c,k5,6,71/45bits. Pdifference4products/max4,4,49/36bits. Thirdsource46products/maxN,c5,8/99bits;positive15products/max5,8/256bits. D3source61products/max5,8,62/52bits;positive30products/max7,9,4/470bits. Monic34products/max4,4,48/27bits. No finitepoint proof or timeout treatedassuccess.',
 'remaining':'V0allASexclusion/recognitionstillOPEN;globalmonicN3nowreadyforboundedunit-pivotactualPmoduleorclosedfurthercoefficientcases. EntireA0necessarydim<=1 retained196. Z0/openVZ/CuVunitDelta0/otherparents/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_V_ZERO_SPECTRAL_POLES_AND_GLOBAL_MONIC_N_FRAMES',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'V-zero spectral poles/monic frames certificate mismatch'
