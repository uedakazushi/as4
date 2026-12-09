#!/usr/bin/env python3
"""All closed A2 exclusion on L-zero and exact Z-centered unit-end parameter frames."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_proper_L_zero_finite_AS import compute as compute209,CERT as BASE209
from first_I_diagonal_A_zero_proper_L_zero_finite_AS import X3_input
from first_I_diagonal_A_zero_L_zero_A2_Z_centered_unit_end_frames import INPUT,A2_closed_source,A2_positive,Z_centered_source_and_unit_ends,p7_monic_module,p0_unit_adic_module,m0_unit_adic_quadratics,true_m_action_module,actual_P_m2_unit_target
CERT='certificates/first_I_diagonal_A_zero_L_zero_A2_zero_all_closed_AS_exclusion_Z_centered_p7_m3_unit_end_frames.json.gz'
HELPERS=['first_I_diagonal_A_zero_L_zero_A2_Z_centered_unit_end_frames','first_I_diagonal_A_zero_proper_L_zero_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute209();assert previous==archive(BASE209),'fresh209 full L0/H2/X3 actual source mismatch'
    L=previous['fresh_proper_L_zero_all_workingunit_images_thirteen_necessities_actual_P_unit_target'];F=X3_input(L);A=A2_closed_source(F);AP=A2_positive(A,archive(INPUT),F)
    Z=Z_centered_source_and_unit_ends(L);P=p7_monic_module(Z);PA=p0_unit_adic_module(Z);M=m0_unit_adic_quadratics(Z);MA=true_m_action_module(M);MP=actual_P_m2_unit_target(MA)
    assert P['status']=='ALL_L0_GLOBAL_P7_MONIC_M_K_MODULE_SOURCES_NATIVE_PASS'
    assert PA['status']=='ALL_L0_A2_UNIT_CENTERED_P_ADIC_DEGREE_SIX_SOURCES_NATIVE_PASS'
    assert M['status']=='ALL_L0_H2_UNIT_CENTERED_M_ADIC_QUADRATIC_SOURCES_NATIVE_PASS'
    assert MP['status']=='ALL_L0_H2_UNIT_CENTERED_ACTUAL_P_TRUE_M2_TARGET_NATIVE_PASS'
    assert time.monotonic()-st<600;signal.alarm(0)
    pins=[BASE209,INPUT,'code/verify_first_I_diagonal_A_zero_proper_L_zero_finite_AS.py']+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ALL_CLOSED_L_ZERO_A2_BOTH_ROOTS_ORIGINAL_AS_EXCLUDED_AND_Z_CENTERED_P7_M3_UNIT_END_FRAMES_COMPLETE',
    'scope':'FirstIdiagonaloriginalmainPunitAS,A=0D=1,regularu,n!=-1,0,3,kappa=i*k,k2!=1,L=nrc+r2c2-rc+1=0,allclosedparameters/bothuroots/negativeNak. A2=k2+k+1ASunitONLYonL0. AllproperAShasm=Z/(2p)=M/2unit;actualreferenceF0p7/m3hasbothpendsandbothmendsASunits. EntireL0finite9360retained,notwholeL0ASempty/notglobalA2ASunit/notASsufficiency/isoclasscount.',
    'fresh209_full_all_closed_L0_H2_X3_actual_P_and_finite9360_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
    'fresh_all_both_A2_closed_actual_scalar_and_P_sources':A,
    'fresh_all_both_A2_closed_full_polynomial_positive_actual_P_identity':AP,
    'fresh_actual_Z_centered_m_unit_forward_map_all_workingunits_and_five_reference_end_coefficients':Z,
    'fresh_p7_monic_full_thirteen_necessities_and_actual_P_unit_module':P,
    'fresh_A2_global_ON_L0_p0_unit_adic_p_degree_six_full_necessities_and_actual_P_unit':PA,
    'fresh_H2_global_ON_L0_m0_unit_adic_quadratic_necessities_and_actual_P_unit':M,
    'fresh_true_m_m2_necessary_actions_after_unit_normalization':MA,
    'fresh_actual_P_true_m2_unit_target_and_full_action_chain':MP,
    'all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign_retained':9360,
    'normalized_AS_candidate_bound_both_u_per_fixed_m_k_per_Nak_sign':14,
    'logical_bridge':'Fresh209WHOLEequalsgoldincluding208globalqplus/C3,193actualQ/phaseunique,194actualPbridge,allL0scalar/Psources,X3all3ASempty,H2allclosedASempty/finite9360. NewA2irreduc2fieldallquotientmultiplybacks/scalarinverses/unitimagesofSAMEoriginal13scalarNecandactualC2PunitT. Fixed13QQ[p,c,k]weights6nonzeroFULLsumwiVi-Dold*T=A2Q,noκden=>ALLbothconjugatesASemptyONproperL0;CuL0183empty/C0L=1retained209glueentireL0A2unit. Actualm=Z/(2p)=M/2ASunit,c=(2p*m-2p2*k2-(p-1)t)/(2p),all13Nec/P/workingunitimagesandZimage=2pmchecked. CenteredF0exactp7LC=-4*qminus*(k+1)2*t2*k4,p0=qminus*k2*t2*A2^2,m3LC=4p4*k*(k-1)*(k+1)*X3,m0=-qminus*(p-1)*k2*t2*(p+1)2*H2^2,k0=-4p5m2;allknownASunitsONL0. p7moniclongdivisionall13Nec/P=>p<=6;alternativep0positiveF0subtraction/exactpASunitdivision/ONLYknownunitcontents=>smallerp6frame,actualPp6m6k36. m0positiveF0subtraction/exactmASunitdivision=>m<=2quadratics,actualPp13m2k29. ALLpositiveweights/reconstruct/fullnativeunitdenverified. Truem/m2actionsBEFOREunitnormalizationreducingmonicm3=>lowNecsource8m1p8m2k22;actualPtrueM2unitp11m2k29,noPtreatedasnecessity. Actualp7necessity<=7physicalpperf(m,k),thenexplicitc,n,r/uniquephase/2u=>14normalizedAScandidatesperfixedm,k/sign. WholeL0finite9360retained;ASempty/recognitionOPEN.',
    'retained_verification_scope':'Fresh209WHOLEequalsfixedgold,newallclosedA2source+literalpositivePidentity+Zcoordinate+allunitendcoefficients+allp6/m2/trueactionsfullchar0native. OriginalA2Dixon534x1370rank508discoveryseparatefromnewfullpolynomialliteralweightsreplay. Oldfailedgenericchar0GB/boundedmatrices/mod1009unitidealNOTusedasproof. CuL0183/C0emptyretainedinside209.',
    'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/actualparameterdegree100/40000bits/100kterms/matrix2m. A2closeddiscovery53native/max0,19,12,5/698bits;fixedFULLidentityseparate. Zcentered499products/maxp,m,k18,8,26/25bitsplusfiveunitendchecks. p7monic1281/max18,14,93/50bits;p0adic1681/max18,10,60/37bits;m0adic959/max22,8,45/36bits;truemactions267/max19,3,43/31bits;actualPtrueM2target42/max16,3,36/26bits. UnknownκannnotASinverted,allfieldrootsclosed,nostopgateextension.',
    'remaining':'L0A2all2closedASemptyCOMPLETE,A2unitONLYonL0;globalZcenteredp7/m3unitendsandp6/m2positiveactualPframesCOMPLETE. L0remainingfinite9360ASrecognition/exclusion/isomorphism/wholeLunitparentcurve/finite43770envelope/otherparents/forms/globalAS4OPEN.',
    'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ALL_CLOSED_L0_A2_AND_Z_CENTERED_UNIT_END_FRAMES',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'L0A2/Zcenteredunitendframes certificate mismatch'
