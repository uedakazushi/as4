#!/usr/bin/env python3
"""All-closed proper Delta-zero finite AS envelope, including bad linear fibers."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2 import compute as compute216,CERT as BASE216
from first_I_diagonal_A_zero_Delta_zero_coprime_scalar_finite_AS import coprime_scalar_frames

CERT='certificates/first_I_diagonal_A_zero_Delta_zero_Z_unit_coprime_scalar_local_intersection710_finite1420_entire_proper3400_expanded_exception35710.json.gz'
HELPERS=['first_I_diagonal_A_zero_Delta_zero_coprime_scalar_finite_AS','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2','first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute216();assert previous==archive(BASE216),'fresh216 entire first-LC closed exclusion/free2/actual original Hps sources mismatch'
    frames=coprime_scalar_frames(previous);assert frames['full_QQ_parameter_gcd_is_one']and frames['all_raw_wedge_multipliers_are_base_AS_units']
    assert frames['all_closed_proper_Delta_zero_Z_unit_normalized_AS_bound_both_u_per_sign']==1420
    assert frames['all_closed_entire_proper_Delta_zero_normalized_AS_bound_both_u_per_sign']==3400
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE216]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ALL_CLOSED_PROPER_DELTA_ZERO_Z_UNIT_COPRIME_SCALAR_INTERSECTION710_PHASE_WEIGHTED_FINITE1420_ENTIRE_PROPER_DELTA3400_EXPANDED_EXCEPTION35710_COMPLETE',
        'scope':'First I diagonal original main-P-unit AS,A0D1,proper C(u-C)unit,ALL closed Delta=(r-1)*((kappa²+1)²-4)-2*(kappa²+1)=0,bothu/negativeNak. Delta0Zunit normalizedAS<=1420/sign,entireproperDelta0<=3400/sign. Finite envelope only,not AS exclusion/recognition/isomorphism.',
        'fresh216_whole_original_LC_closed_AS_exclusion_rank2_source_replay_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_actual_primitive_scalar_wedges_coprimality_and_local_phase_fiber_counts':frames,
        'all_closed_proper_Delta_zero_Z_unit_normalized_AS_bound_both_u_per_sign':1420,'all_closed_entire_proper_Delta_zero_normalized_AS_bound_both_u_per_sign':3400,'expanded_entire_A_zero_finite_exception_union_bound_both_u_per_sign':35710,
        'logical_bridge':'Fresh216WHOLE reproduces original proper hps bridge,allclosed J0 exclusion/Junit/globalpatchmonich2/H3-and12NecP hlinear. Strip only physical workingunits/Junit from rows11/2/5/6. Exact L=-(Nec2+Nec6)/6 is necessary,withNec2=-(3k+7)L,Nec6=(3k+1)L; neither unknown k factor inverted. Scalar wedges11-5andL-5 normalized by known baseASunits have exact bidegrees(7,53),(6,56),QQgcd1. Full raw wedge=ASbaseunit*primitive scalar. Minimal bihomogenizations have no common components inP1xP1=>intersectionlength<=710. At good phase basepoint any one linear coefficient nonzero=>hunique. At bad phase point all three leading and constant coefficients vanish=>both scalars in m²,local Artin intersection length>=3>=2;actual global monic h2 bounds h fiber2. Thus every phase fiber<=local intersection length,sum<=710. Physical rational n/r/c/phase map unique forfixedh,p,k and2u=>1420/sign. Add oldentireZ0bound1980=>properDelta0<=3400. Enlarge oldfiniteexception34290 bynewDelta0Zunit1420=>35710;oldsubsetbound34290 retained. Outside enlargedexception properopen has Delta nonzero as well as old quadraticpatch cover. All counts normalized candidates,notisoclasses.',
        'retained_verification_scope':'Fresh216WHOLE equals fixed gold,including fresh206WHOLE,actualDelta/unitgraphs,ABBezout/closedLC positiveP and rank2. Retained212V/208units/214Z0and34290 through216 theorem/allpins,notwholeold reruns again. New primitive sources/exact commonL/rawunitwedges/gcd/bidegrees all fullQQ native. Local intersection/fiber count is proved in TeX;not claimed formal verification/point testing.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/matrix2mcells. Original kappa retained. No expanded degree710 elimination polynomial,renaming or chunking. High closed roots counted through unexpanded projective intersection of actual bounded-degree polynomials.',
        'remaining':'ProperDelta0 now finite envelope3400 andnewDelta0Zunit1420,not AS excluded/recognized. Enlarged exception35710 includesold34290. Delta nonzero proper open curve and all finite classification/ASsufficiency/isomorphism/Cu/L0/othercharts/forms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ALL_CLOSED_PROPER_DELTA_ZERO_FINITE1420_3400_EXPANDED_EXCEPTION35710',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'properDelta-zero finite local-intersection certificate mismatch'
