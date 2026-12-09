#!/usr/bin/env python3
"""Entire Z/VZ bound 1980 by local intersection lengths and a scalar k30 unit-end frame."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_k17_bidegree_finite_AS import compute as compute213,CERT as BASE213,BASE205,V212,CU203,O206
from first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS import scalar_k30_frame,intersection_multiplicity_weight

CERT='certificates/first_I_diagonal_A_zero_Z_zero_scalar_k30_unit_end_five_minors_local_intersection_finite1980_exception34290.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Z_zero_k17_bidegree_finite_AS']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute213();assert previous==archive(BASE213),'fresh213whole/fresh205whole/k17all11/gcd/bidegree mismatch'
    full205=archive(BASE205)
    assert hashlib.sha256(json.dumps(full205,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh205_full_original_ell_Q_P_W_exclusion_adic_minors_sha256']
    E=full205['fresh_global_VW_unit_ell_adic_11_necessities_and_actual_P_unit']
    for path in [V212,CU203,O206]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['all_closed_entire_V_zero_original_AS_empty']and archive(V212)['entire_A_zero_parent_V_is_AS_unit']
    frame=scalar_k30_frame(previous,E);count=intersection_multiplicity_weight(previous,E)
    assert count['all_closed_Z_zero_and_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign']==1980
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE213,BASE205,V212,CU203,O206]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_Z_ZERO_SCALAR_K30_UNIT_END_LOCAL_INTERSECTION_MULTIPLICITY_FINITE1980_VZ1980_EXCEPTION34290_COMPLETE',
        'scope':'FirstIdiagonaloriginalmainPunitAS,A0D1,n!=-1,0,3,regularu,kappa=i*k,k2!=1,entireZ0/VZallclosed/allC/bothuroots/negativeNak. GlobalVunit/wholeV0ASempty212retained. Z0ASnecessarysetfinite1980/sign;notASexistence/isoclasscount/fullZ0empty/globalAS4completion.',
        'fresh213_full_k17_all11_bidegree_phase_fiber_replay_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_scalar_k30_monic_unit_end_one_parameter_free_envelope_and_five_actual_minor_frames':frame,
        'fresh_exact_quadratic_AS_unit_identity_and_local_intersection_weighted_fiber_bound':count,
        'entire_Z_zero_and_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':1980,
        'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign':34290,
        'logical_bridge':'Fresh213WHOLEequalfixedgoldincludesfresh205WHOLEequalfixedgold. 205archivehashrecheckedagainstfresh205outputhash,soEisexacttheregeneratedsource,notanunverifiedsourceassumption. Fp15k30necessaryhasLC16(2p-1)^6(p+1)^9andk0bar4p8(p+1)^3ASunits;overR0=QQ[p,(p*(p+1)*(2p-1))^-1monicHfree30basis/k-inverse. Fivegenuineactualellcoefficientminorsfullyrebuilt,onlyASunitcontentsdivided,k29framespositive. Localweight:raw=scale*U*F,q2r0²-q1r0r1+q0r1²,UASunit. AtbadASpairr0=r1=0=>F_localinm²;G_localinm,intersectionfinite=>localArtinlength>=2bycotangentdimension. Goodpair<=1ell,bad<=2ellbyglobalVunitmonicQ0,each<=localintersectionlength. TotalP1xP1intersection990=>allactual(p,k,ell)<=990,uniquephysicalparams/phase*2uroots=>1980. Noextra254add. CuZ0empty202/C0empty179/V0empty212glueentireVZ. Retained203Cu15480+206badleading16830+1980=>34290finiteexceptionenvelope,notwholeA0AScount.',
        'retained_verification_scope':'Fresh213wholeincludingfresh205whole/k17all11frames/gcds. Newscalarκ30LC/k0units/all31coefficients/k-inverse/fiveactualminors/k29frames/fullquadraticidentityandunitfactorrecomputed. Localintersectionlengthweightisananalyticproof;notcomputationalASsampling. 212globalVunit/203and206finiteboundsbyadoptedtheorems/allpinnedhashes,nottheirwholeexecutionsagain. Oldgolds/helpersunchanged.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/actualeachvariabledegree100/40000bits/100kterms/matrix2mcells. Newscalarκ30/companionidentity/allfiveoriginalminors/positiveκ29framesfullnative. 990intersection/1980fiberintegerboundsNOTexpandedhighparameterdegreepolynomials. WIPHermite/univariatecircuitstopsnotadoptedasASexclusion.',
        'remaining':'EntireZ0/VZfinite1980/globalA0finiteEXCEPTIONenvelope34290/scalarκ30one-parameterunit-endframeCOMPLETE. FullZ0/L0ASexclusion/recognition/isomorphism/L0finite9360/remainingpropercurve/othercharts/forms/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_Z_ZERO_SCALAR_K30_LOCAL_INTERSECTION_FINITE1980_EXCEPTION34290',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireZ0scalarκ30intersection1980 certificate mismatch'
