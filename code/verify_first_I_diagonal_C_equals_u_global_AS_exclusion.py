#!/usr/bin/env python3
"""Exclude all closed C=u original AS candidates by a low n-linear necessity."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion import compute as compute202,CERT as BASE202
from first_I_diagonal_C_equals_u_global_low_n_linear_positive_P import INPUT,original_n_low_sources,low_linear_LC_unit,scalar_necessities_and_positive_P

DELTA221='certificates/first_I_diagonal_C_equals_u_graph_Delta_zero_all_closed_original_AS_empty_four_bounded_low_rows_two_k72_scalar_minors_global_all_C_Delta_unit.json.gz'
LC222='certificates/first_I_diagonal_C_equals_u_r14_scalar_LC_cubic_quintic_closed_positive_units_global_monic_r14_true_r_action_fixed_kappa_fibers84.json.gz'
Z224='certificates/first_I_diagonal_A_zero_entire_Z_zero_physical_y_low_linear_k2plus3_closed_two_positive_weights_three_scalar_P_unit_global_Z_unit_exception32310.json.gz'
C0179='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
OPEN206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_entire_all_closed_original_AS_empty_low_n_linear_LC_unit_two_parameter_three_scalar_positive_P_global_C_minus_u_unit_exception16830.json.gz'
HELPERS=['first_I_diagonal_C_equals_u_global_low_n_linear_positive_P','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute202();assert previous==archive(BASE202),'fresh202 WHOLE own original Cu norm/minors/P and Z0 positive exclusion mismatch'
    retained=[DELTA221,LC222,Z224,C0179,OPEN206]
    for path in retained:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(Z224)['entire_A_zero_parent_Z_is_AS_unit']and archive(Z224)['entire_A_zero_parent_VZ_is_AS_unit']
    fixed=archive(INPUT);S=original_n_low_sources(previous,fixed);U=low_linear_LC_unit(S,fixed);P=scalar_necessities_and_positive_P(S,U,fixed);assert U['a_is_AS_unit_on_entire_Cu']and P['entire_all_closed_C_equals_u_original_AS_empty']
    bound=archive(OPEN206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound']['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign'];assert bound==16830
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE202]+retained+[INPUT]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_ALL_CLOSED_C_EQUALS_U_ORIGINAL_AS_EMPTY_GLOBAL_C_MINUS_U_AS_UNIT_FINITE_EXCEPTION16830_COMPLETE',
        'scope':'FirstI diagonal regularA0D1 originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k²!=1,ENTIREC=u/ALLclosedr,k,n/bothuroots/negativeNak. CuASempty, noforeignpropernorZ0specialization. EntireAS4OPEN.',
        'fresh202_whole_original_Cu_norm_sixteen_minors_actual_P_and_Z0_positive_exclusion_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_own_Cu_original_n3_four_positive_necessities_and_two_low_differences':S,
        'fresh_two_QQ_parameter_weights_closed_LC_a_zero_exclusion_and_global_unit':U,
        'fresh_three_actual_scalar_necessities_and_full_QQ_positive_actual_P_unit_identity':P,
        'entire_all_closed_C_equals_u_original_AS_empty':True,'entire_A_zero_parent_C_minus_u_is_AS_unit':True,'entire_A_zero_parent_all_original_AS_candidates_are_proper':True,
        'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_sign':bound,
        'logical_bridge':'Fresh202WHOLE matchesfixedgold: actualoriginalCuquadraticphaseQ/Pnormand16minors/actualPtarget, allM/Zmaps, allclosedZ0exclusion. RetainedCuunitgatesfrom202lineageplus221physicalgraphDeltaunitand222globalCuLCf3/f5,allpins. NoZ0/properLtransfer. Ownactualn3referenceunitLC; originalNec9/10/3/14positiveleadingn3reductions thenknownunitcontent/numericdifferences=>Ln1r2k4from10-minus9andNn2r8k15from14-minus3. L=a*n+bnecessaryALLCu. TwofixedQQ[r,k]weights WA*a+WB*b=2*k*(r-1)*K exactknownASunit. Ona0,L=>b0 contradiction; henceaASunitALLclosedCuandn=-b/aunique. Noassumedk²+3/F2/F3unit. FULLhomogeneousA^d*P-Lquotient=scalarforownreferenceQ0/rawNec13/low14minus3/actualPtarget. ThreeactualscalarNecbidegreesr5k16,r7k22,r7k18. ActualscalarPunitT r13k29, positivefixedthreeQQweights sumWiSi=B*T, B=r(r-1)(r+1)*k(k-1)(k+1)t*qminus*qplus*C3*f3*f5 knownCuASunit. Fullnativeactualr17k60/1551bits givesunitcontradictionALLCu. RetainedC0empty179=>allparentASproper; C-uunitglobal. Retained224wholeZ0empty/globalVZunit; removeoldCu15480finiteexceptionfrom32310leavesbadleading16830,notfullparentAS/isoclasscount.',
        'retained_verification_scope':'Fresh202WHOLE equalsoldgold. Allnewminimalfouroriginaln3positiveunitdivisions/twolowdifferences/twoQQparameterLCidentity/fourfullhomogeneousoriginalneliminationbridges/threeQQscalarpositiveactualPidentity recomputednative. Old221/222/224/179/206adoptedtheoremsandALLpinnedhashesretained,notwholereruns. Discovery1092x1759/1926288augmentedcells/rank1028/Dixon5.653s notusedbyfixedproof,onlyliteralQQweights/fullpolynomialreplay. NocharpGB/pointsampling/CRTintheproof.',
        'resource_controls':'Meaningfulstage120s/whole600s/2GiB/native1mproducts/eachactualvariable100/40000bits/100kterms/2mcoefficientcells. No coordinate rename/chunking: actualn,r,kretained; nonlinearclosedLCtreatedbeforea^-1. Allpolynomialhomogeneousreconstructionsfullyreplayed. OriginaldiscoveryfullCu14Nec/42actionsmaxn8r33k78,1357products/65bits; newminimalprefixsmaller. TwoLCidentityweightsr<=3k<=11, targetknownunit. Finalthreeweightidentitymaxr17k60/1551bits.',
        'remaining':'EntireCuASempty/globalC-uunit/allparentASproper/finiteexception16830 COMPLETE. RemainingproperopenVZunitcurve/badleading16830/L09360/ASrecognition/sufficiency/isomorphisms/otherparents/forms/semisimple-unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_ALL_CLOSED_C_EQUALS_U_ORIGINAL_AS_EMPTY_GLOBAL_C_MINUS_U_UNIT_EXCEPTION16830',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireCuASempty/globalCminusUunit fixedcertificate mismatch'
