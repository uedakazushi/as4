#!/usr/bin/env python3
"""All-closed Z quadratic patches and uniform finite fibers over the entire A0 parent."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_V_zero_positive_monic_N2 import compute as compute198
from first_I_diagonal_A_zero_closed_V_Z_curve_sources import Z_zero_source
from first_I_diagonal_A_zero_Z_quadratic_and_uniform_parent_fibers import Z_quadratic_patch,retained_cubic_and_Cu_phase
BASE='certificates/first_I_diagonal_A_zero_rc_plus_one_zero_all_closed_and_shared_square_resultant_curve.json.gz'
CURVE='certificates/first_I_diagonal_A_zero_all_closed_normalized_necessary_curve.json.gz'
V2='certificates/first_I_diagonal_A_zero_V_zero_positive_monic_N2_necessary_all_closed.json.gz'
CU='certificates/first_I_diagonal_C_equals_u_generic_support_and_closed_V_finite_bound_all_closed.json.gz'
CU0='certificates/first_I_diagonal_C_equals_u_V_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
M='certificates/first_I_diagonal_A_zero_M_zero_all_closed_and_proper_phase_unique_dimension_two.json.gz'
P3='certificates/first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge_and_finite_cubic.json.gz'
CERT='certificates/first_I_diagonal_A_zero_Z_zero_all_closed_quadratic_and_entire_parent_uniform_finite_fibers.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_quadratic_and_uniform_parent_fibers','verify_first_I_diagonal_A_zero_V_zero_positive_monic_N2','first_I_diagonal_A_zero_closed_V_Z_curve_sources','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));paths=[BASE,CURVE,V2,CU,CU0,C0,M,P3]
 for path in paths:
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 fresh198=compute198();assert fresh198==archive(V2);z=Z_zero_source(archive(BASE));patch=Z_quadratic_patch(z);cubics=retained_cubic_and_Cu_phase(archive(CU),archive(P3))
 assert patch['all_LC_VZ_and_monic_and_overlap_coefficients_exact']and cubics['all_open_V_actual_cubics_and_Cu_phase_coefficients_exact']
 assert time.monotonic()-st<600;signal.alarm(0);pins=paths+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_PROPER_Z_ZERO_QUADRATIC_PATCHING_AND_ENTIRE_A_ZERO_UNIFORM_FINITE_N_PHASE_FIBERS_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC/ALLclosedcoefficientvalues. EntireA0 AS=>atmost3nvaluesanduniquenormalizedphasepern foreachfixedphysicalu/C/k;<=3normalizedphysicalcandidatesperu/C/k,<=6includingbothurootsperr/c0/kperNaksign. ProperclosedZ0:foreachp=rc0/k atmost2N=n+p roots,<=4bothurootscandidates. ClosedV0proper<=2nroots from198;CuV0empty. NoASsufficiency/isoclass/globalAS4completionclaim.',
 'fresh_entire_revision198_positive_monic_N2_and_197_replay':fresh198,
 'fresh_Z_zero_allclosed_physical_parameter_and_actual_Q_P_source':z,
 'fresh_Z_zero_V_unit_actual_monic_quadratic_and_closed_overlap':patch,
 'fresh_retained_actual_open_V_cubics_and_Cu_phase_coefficient':cubics,
 'logical_bridge':'FreshZ0sourceglobalr=2p2/D,c=D/(2p),N=n+p,D=t(1-p)-2p2k2physicalunit. ActualQ0N2LCsatisfies t*LC=p3*VZ, VZ=2A*p2-B*D;V=VZ/Dexact. OnVZunitQ0/LCactualmonicN2/fullthreecoeffreconstructionandallworkingdenunitschecked. OnVZ0,gcdA_B1andphysicalrunitderiveA/Bunits,andcZ-cV=-VZ/(2pB)exact;henceactual198V0globalmonicN2applieswithcV=A*p/B,Nunchanged. TwoactualpatchescoverALLproperZ0includingallF13roots/leadingdropswithoutassumingF13unitorexcluded. <=2Nroots per p/k,finiteuroots/phaseunique=>4candidates. GlobalA0:properVunit194actualH3monicn3,properV0198monicN2;CuVunit190actualnormmonicn3,CuV0empty191;C0empty179. NewliteralpolynomialLCchecksproper=-2r2t2V,Cu=r2t2V/4 andallmoniccoeffreconstructions. Cuactualzlinearcoefficient=-r*M/2exactandMunit193soCuuniquenormalizedphase,properunique193. ThusALLC/allclosedn<=3andphaseuniqueeachn;bothuroots<=6physicalnormalizedcandidatesperr,c0,kperNaksign. Candidatesneednotexist/AS/isomorphic. NegativeNakGaussianconjugate.',
 'retained_verification_scope':'Entire198freshreplaymatchesfixedgold(including197wholefreshreplay/closed4κgates/113positivecircuit). Fresh196Z0allphysicalmapsandactualQ/Ppullbacks,actualLC_VZ/monic/overlapidentities;freshLC/fullmoniccoefficientchecksfromliteral190/194actualnecessarypolynomialsandCuactualzlinearcoefficient. 193M/phaseunique,191CuV0empty,179C0empty retainedliteralproofs/allpinnedhashes,notoldwholeexecutions.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. NewZ0patch27products/maxN,p,k2,7,12/9bits;freshZ0source374products/max5,19,32/33bits includingexistingpseudopair. 198113nodecircuit449products/max5,6,88/6034bitsretainedfresh. F13genericclosedfieldcandidate120sSTOPafterstd4/targetreduce isNOTASexclusion;patchproofdoesNOTneedF13inverseorclassification. No capraised.',
 'remaining':'EntireA0normalizednecessarylocusdim<=1retained196,nowuniformn/phasefibersfiniteallC;properV0/Z0N2patchesallclosed. ActualASexclusion/recognitiononremainingcurves,allparameteridentifications/isomorphisms,otherparents/Omega/boundaries/forms/globalAS4OPEN. F13ASexclusionunprovedandnotneededforquadraticpatching.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_Z_ZERO_QUADRATIC_AND_ENTIRE_A_ZERO_UNIFORM_FINITE_FIBERS',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'Z quadratic/allparentuniformfinitefibers certificate mismatch'
