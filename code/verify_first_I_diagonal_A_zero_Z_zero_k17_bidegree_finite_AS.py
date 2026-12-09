#!/usr/bin/env python3
"""All-closed Z-zero k17 frame and normalized AS bound 2488, exception envelope 34798."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_ell_adic_finite_AS import compute as compute205,CERT as BASE205
from first_I_diagonal_A_zero_Z_zero_k17_bidegree_finite_AS import k17_unit_end_frame,refined_bidegree_and_phase_fibers

CERT='certificates/first_I_diagonal_A_zero_Z_zero_k17_unit_end_all_source_frames_bidegree_phase_fiber_finite2488_exception34798.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
CU203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
O206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_k17_bidegree_finite_AS','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Z_zero_ell_adic_finite_AS']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute205();assert previous==archive(BASE205),'full fresh205 original Z sources/allW closed exclusions/ell-adic/minors mismatch'
    for path in [V212,CU203,O206]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['all_closed_entire_V_zero_original_AS_empty']and archive(V212)['entire_A_zero_parent_V_is_AS_unit']
    E=previous['fresh_global_VW_unit_ell_adic_11_necessities_and_actual_P_unit'];M=previous['fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2']
    frame=k17_unit_end_frame(E);bound=refined_bidegree_and_phase_fibers(E,M)
    assert len(frame['records'])==11 and bound['all_closed_Z_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign']==2488
    cu=archive(CU203)['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3'];o=archive(O206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound']
    assert cu['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480 and o['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign']==16830
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE205,V212,CU203,O206]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ALL_CLOSED_Z_ZERO_K17_UNIT_END_FRAME_FINITE2488_ENTIRE_VZ2488_EXCEPTION34798_COMPLETE',
        'scope':'FirstIdiagonaloriginalmainPunitAS,A0D1,n!=-1,0,3,regularu,kappa=i*k,k2!=1,entireZ0/allclosed/allC/bothuroots/negativeNak. 212VglobalASunitretained. ProperZ0normalizedASbound2488/sign;CuZ0empty202/C0empty179=>allC;V0empty212=>entireVZsame2488. NoASexistence/isoclasscount/globalAS4completion.',
        'fresh205_full_original_ell_Q_P_W_exclusion_adic_minors_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_global_k17_monic_unit_end_free_envelope_and_all11_positive_source_reductions':frame,
        'fresh_positive_ell2_resultant_bidegree_coprime_pairs_and_actual_phase_fiber_count':bound,
        'entire_Z_zero_and_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':2488,
        'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign':34798,
        'logical_bridge':'Fresh205WHOLEincludes204originalZ0Q/P/WallclosedASexclusion/ellunitcoordinate/all12elllinearrows/referenceell2monic/twoactualminors. Row1R=r1ell+r0hask17LC(2p-1)^4(p+1)^5/6andk0bar=-ellp4(p+1)/24ASunits. NecessarymonicHoverR=QQ[ell,p,(ell*p*(p+1)*(2p-1))^-1givesfree17basisandk-inverseexact. All11otheractualNec/Ppositivelyreducedtonumeratork<=16withprovedunitdenominators. NewFULLpolynomialidentityr1²Q0+pwR=unit*F,p/k15/30;retainedGminor(1,11)p/k17/32,gcd1=>P1xP1Bezout990allclosedpairs. Actualr0p9k17/r1p7k15gcd1=>badphasefiberpairs<=254. IfRellLCr1nonzero,ellunique;onASr1zero=>r0zero,referenceell2monicgives<=2ell. Hence<=990+254actual(p,k,ell),uniquephysicalr,c,n/normalizedphaseand2uroots=>2488/sign. RetainedCuZ0empty202/C0empty179/V0empty212glueallC/VZ. RetainCu15480/openbadleading16830=>34798finiteexceptionenvelope,outsidepropercurveOPEN.',
        'retained_verification_scope':'Fresh205WHOLEequaloldgold;newk17LC/k0unit/inverseaction/all11positiveκreductions/fullQ0-row1resultant/unitcontent/nativegcds/bidegreesrecomputed. P1xP1intersection/fiberboundareanalyticproofsusingexactdegrees,gcds,notpointtests/high-degreeelimination. Retain212globalVunitand203/206boundsbytheorems/fixedgolds/allpinnedhashes,notfullreruns. Oldgolds/helpersunchanged.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/actualeachvariabledegree100/40000bits/100kterms/matrix2mcells. k17all11frame2629products/maxell,p,k12,44,40/113bits;newresultant18products/max2,21,42. Bounds990/254/2488areintersection/fiberintegerbounds,NOTexpandedk990/k254polynomials.',
        'remaining':'EntireZ0/VZfinite2488/globalA0finiteEXCEPTIONenvelope34798andk17frameCOMPLETE. FullZ0ASexclusion/recognition/isomorphism/L0finite9360/remainingpropercurve/othercharts/forms/globalAS4OPEN. ModularfivewedgeunitandD4liftwithp>100arenotchar0ASproof;nohardcapextended.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ALL_CLOSED_Z_ZERO_K17_UNIT_END_FINITE2488_EXCEPTION34798',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'allclosedZ0k17bidegree2488 certificate mismatch'
