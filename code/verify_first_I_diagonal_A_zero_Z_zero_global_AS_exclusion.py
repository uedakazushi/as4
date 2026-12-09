#!/usr/bin/env python3
"""All closed Z=0 original AS candidates are empty; global parent Z unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_W_all_closed_AS_exclusion import compute as compute204,CERT as BASE204
from verify_first_I_diagonal_A_zero_Z_zero_ell_adic_finite_AS import CERT as BASE205
from first_I_diagonal_A_zero_Z_zero_global_low_linear_positive_P import INPUT,physical_y_sources,closed_k2plus3_and_global_linear_unit,scalar_necessities_and_positive_P

QP208='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
CU202='certificates/first_I_diagonal_C_equals_u_Z_zero_M_quadratic_positive_k36_P_AS_exclusion_all_closed.json.gz'
C0179='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CU203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
OPEN206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_Z_zero_physical_y_low_linear_k2plus3_closed_two_positive_weights_three_scalar_P_unit_global_Z_unit_exception32310.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_global_low_linear_positive_P','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Z_zero_W_all_closed_AS_exclusion']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute204();assert previous==archive(BASE204),'full fresh204 original Z0 ell Q/P and W0 exclusion mismatch'
    retained=[BASE205,QP208,V212,CU202,C0179,CU203,OPEN206]
    for path in retained:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['entire_A_zero_parent_V_is_AS_unit']
    assert archive(CU202)['status']=='ALL_CLOSED_C_EQUALS_U_Z_ZERO_ORIGINAL_AS_EXCLUDED_BY_POSITIVE_K36_ACTUAL_P_IDENTITY_COMPLETE'
    assert archive(C0179)['status']=='ALL_CLOSED_C_ZERO_ALL_OTHER_INTRINSIC_RATIOS_ORIGINAL_AS_EXCLUSION_COMPLETE'
    assert archive(QP208)['status']=='ENTIRE_A_ZERO_ALL_C_ALL_BOTH_CLOSED_QPLUS_ROOTS_ORIGINAL_AS_EXCLUDED_AND_GLOBAL_QPLUS_AS_UNIT_COMPLETE'
    fixed=archive(INPUT);S=physical_y_sources(previous,archive(BASE205),fixed);C=closed_k2plus3_and_global_linear_unit(S,fixed);P=scalar_necessities_and_positive_P(S,C,fixed)
    assert C['all_closed_proper_Z0_k2plus3_zero_original_AS_empty']and P['all_closed_entire_proper_Z_zero_original_AS_empty']
    cu=archive(CU203)['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3'];op=archive(OPEN206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound']
    assert cu['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480 and op['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign']==16830
    bound=15480+16830;assert bound==32310;assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE204]+retained+[INPUT]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_ALL_CLOSED_Z_ZERO_ORIGINAL_AS_EMPTY_GLOBAL_Z_AS_UNIT_VZ_UNIT_EXCEPTION32310_COMPLETE',
        'scope':'FirstI diagonal originalmainPunitAS,regularA0D1,n!=-1,0,3,kappa=i*k,k²!=1,ALLC/ALLclosedphysicalcoefficients/bothuroots/negativeNak. EntireZ=0 ASempty, Zunitglobalonthisparent. Nototherparents/globalAS4completion.',
        'fresh204_whole_original_Z0_ell_Q_P_and_W0_positive_exclusion_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_physical_y_actual_Q0_and_minimal_five_original_Nec_P_sources_low_L':S,
        'fresh_k2plus3_all_closed_two_QQ_weights_and_derived_a_AS_unit':C,
        'fresh_three_scalar_necessities_and_full_QQ_positive_actual_P_unit_identity':P,
        'entire_proper_Z_zero_original_AS_empty':True,'entire_all_C_Z_zero_original_AS_empty':True,'entire_A_zero_parent_Z_is_AS_unit':True,'entire_A_zero_parent_VZ_is_AS_unit':True,
        'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_sign':bound,
        'logical_bridge':'Fresh204WHOLE equalsoldgold and containsactualallZ0ellQ/P/originalphysicalmaps/W0ASexclusion. Retained212globalVunit makesVWunitonALLproperZ0;205monicell2LC/workingunitlineage and208GLOBALqplus/C3 retainedwithallpins. Physicaly=ell/(k*K),K=2p²k²+2p²k+pk²+pk+p-k²-k-1,isanactualASunitcoordinate. Q0 becomesy2p3k6. Positiveleadingy2reductions oforiginalNec1/11/12/13andactualP15 andknownunitcontentyieldy1rows. ActualNec13-minus-scaledNec12 givesL=ay+b,y1p2k4,b=-d(k-1)(k²+3). Onf=k²+3=0, yunit=>a0, a=2(k+3)(3p²+p-1)modf and(k+3)(3-k)=12-f forceg=3p²+p-1=0. TwofixedQQ[y,p,k]weights ofQ0/Nec1 give1+Ff+Gg exactly, soALLf0ASempty. ThusfASunitonENTIREproperZ0,thenbunit anday=-b implyaASunit. NoDelta0-onlyfunittransfer. FullQ0/LandNec1/L,Nec11/Lpositiveeliminations give3necessaryscalarsbidegrees6/14,9/19,13/27. ActualP15/LgivesASunitT. ThreefixedQQ[p,k]weightssatisfysumWiSi=B*Tfullynative,whereB=p(p+1)(2p-1)*k(k-1)(k+1)t*qminus*qplus*C3*(k²+3)knownASunit. Contradiction. RetainedCuZ0empty202/C0empty179glueALLC,retained212Vglobalunit=>VZunit. DeleteoldZ0finite1980support:exception15480+16830=32310,notASisoclasscount/fullA0bound.',
        'retained_verification_scope':'Fresh204WHOLE alloriginalZ0Q/P/physicalellmaps/Wclosedexclusions fixedmatched. Allnewphysicaly/substitution/unitremoval/positiveQ2reductions/Lidentity/closedf,gQQidentity/threeactualscalarNec/actualPunit/fullthreeweightidentity recomputednative. Old205/208/212/202/179/203/206theoremsretainedbyfixedgoldandALLpinnedhashes,notwholeexecutions. DiscoveryMacaulay1154x1595/1972186augmentedcells/rank1043/Dixon5.825s onlyselectedliteralweights;nomodularrankorfinitepointtestneededbyfixedproof.',
        'resource_controls':'120s meaningfulstage/600swhole/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/2mcoefficientcells. ActualphysicalyunitcoordinatewithFULLkKgraphandsubstitution,notkapparelabel/chunking. Prototypephysicalsource836products/maxy4p23k43/45bits;closed1998productsmaxy5p20k37/71bitsincludesunusedsources;finalfixedthreeweightidentitymaxp18k60/1193bits. Noenlargedcaps.',
        'remaining':'EntireclosedZ0ASempty/globalZunit/VZunit COMPLETE;finiteexception32310. EntireCu15480/properopenVZunitcurve/L09360/ASrecognition/sufficiency/isomorphisms/otherparents/forms/semisimple-unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_ALL_CLOSED_Z_ZERO_ORIGINAL_AS_EMPTY_GLOBAL_Z_VZ_UNIT_EXCEPTION32310',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireclosedZ0ASempty/globalZunit fixedcertificate mismatch'
