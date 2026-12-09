#!/usr/bin/env python3
"""Exclude the first leading-zero locus on proper Delta=0,Z-unit and build rank two."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_open_quadratic_finite_leading_boundary import compute as compute206,CERT as BASE206
from first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2 import scalar_Delta_graphs,delta_openZ_sources,physical_k_sources,first_LC_zero_sources,fixed_closed_LC_zero_P_identity,rank_two_patch

WEIGHTS='research_inputs/first_I_diagonal_A_zero_Delta_zero_Z_unit_first_quadratic_LC_zero_positive_P_weights.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
UNITS208='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
BOUND214='certificates/first_I_diagonal_A_zero_Z_zero_scalar_k30_unit_end_five_minors_local_intersection_finite1980_exception34290.json.gz'
CERT='certificates/first_I_diagonal_A_zero_Delta_zero_Z_unit_first_quadratic_LC_zero_all_closed_AS_empty_and_global_patch_free_rank2.json.gz'
HELPERS=['first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_open_quadratic_finite_leading_boundary','first_I_diagonal_A_zero_open_M_adic_quadratic_finite_leading_boundary']

def canonical(x):return json.loads(json.dumps(clean(x)))

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute206();assert previous==archive(BASE206),'fresh206 entire original Mpc/M-adic/physical hps/quadratic cover mismatch'
    for path in [V212,UNITS208,BOUND214]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['entire_A_zero_parent_V_is_AS_unit']
    scalars=scalar_Delta_graphs();forward=delta_openZ_sources(previous['fresh_physical_h_M_over_p_and_s_c_over_p_unit_scaling']);assert len(forward['records'])==12
    physical=physical_k_sources(forward);assert len(physical['records'])==12
    closed=first_LC_zero_sources(physical);assert len(closed['records'])==6
    identity=fixed_closed_LC_zero_P_identity(closed,archive(WEIGHTS));assert identity['all_closed_proper_Delta_zero_Z_unit_first_LC_zero_AS_empty']
    rank2=rank_two_patch(physical,closed);assert rank2['free_base_rank']==2 and len(rank2['actual_all_H3_and_twelve_Nec_P_h_linear_frames'])==13
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE206,V212,UNITS208,BOUND214,WEIGHTS]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'PROPER_DELTA_ZERO_Z_UNIT_FIRST_QUADRATIC_LEADING_ZERO_ALL_CLOSED_ORIGINAL_AS_EMPTY_AND_UNIFORM_FREE_RANK2_PATCH_COMPLETE',
        'scope':'First I diagonal original main-P-unit AS,A0D1,proper C(u-C) unit,both u roots/negative Nak,ALL closed coefficients. ONLY Delta=(r-1)*((kappa²+1)²-4)-2*(kappa²+1)=0 and Z nonzero. No global proper J unit or entire Delta-zero AS exclusion claimed.',
        'fresh206_whole_original_source_and_M_adic_quadratic_cover_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_actual_Delta_scalar_graphs':scalars,'fresh_forward_t_physical_hps_original_quadratic_sources':forward,'fresh_original_kappa_hps_sources':physical,'fresh_first_LC_zero_coprime_AB_and_original_p_rational_sources':closed,'fresh_fixed_original_QQ_positive_P_unit_AS_exclusion':identity,'fresh_entire_Delta_zero_Z_unit_patch_free_rank2_all_h_linear_sources_and_true_action':rank2,
        'entire_proper_Delta_zero_Z_unit_first_quadratic_LC_is_AS_unit':True,'all_closed_fixed_p_kappa_normalized_AS_fiber_bound_both_u_per_sign':4,
        'retained_entire_Z_zero_normalized_AS_bound':1980,'retained_entire_A_zero_finite_exception_envelope_bound':34290,
        'logical_bridge':'OnDelta0,tR-(t+2)C=8=>Cunit,r=R/C,p=rc,s=1/r=C/R,h=M/p. OriginalV*C=Ar-Bc scalar graph givesV=-tP3/(t+2);globalVunit212=>P3unit. qminus*qplus=Qbase globalunits208. Fresh206WHOLE reproduces original Mpc/M0-adic/hps source bridge. Zunit retained expressly; no hps units used on Z0. Every old unit and original source mapped by Horner and independent full denominator clearing, physical kappa restored exactly. First actual quadratic LC=knownbaseunit*J,J=A(k)p+B(k),A/B degree12,gcd1 with full QQ Bezout. OnJ0,punit impliesA/Bnonzero=>p=-B/A valid ALLclosed. Six original images and all units reproduced; first row hlinear k42,others k69/76. Fixed five-source full QQ identity sumWiFi=Pparameter_unit contradictsAS,all h/k products<=5/100. ThereforeJunit ONDelta0Zunit. Monic first h2 over the explicitly localized base in p/k is free rank2 with basis1,h. Original H3/all12 necessities-P and true h-action reduced positively to h<=1; action satisfies monic relation in all4 entries. Fixedp/k has<=2h*uniquephase*2u=4/sign. Additional original filters remain, so no AS sufficiency or full proper/Delta exclusion.',
        'retained_verification_scope':'Fresh206WHOLE equals fixed gold; its original195/193/194 bridge retained through adopted theorem/allpins, not WHOLE195/193/194 rerun. 212globalV/208qplus-C3units/214Z0finite1980/exception34290 retained by fixed theorems/allpins, not their whole reruns. All new maps, denominators, AB Bezout, fixed original QQ positive P identity, rank2 and h-action full native coefficients. Discovery 606x723 rank595 and finite-field guidance not proof.',
        'resource_controls':'Meaningfulstage120s/whole600s/2GiB/native1mproducts/each actual variable degree100/40000bits/100kterms/matrix2mcells. Forward t mapping additionally checks original kappa weight2dt+dk<=100; actual original kappa restored and every later native product<=100. Fixed positive P identity maxh5/k100/3446bits. No expanded degree>100 h-elimination/resultant, no auxiliary kappa renaming or chunking.',
        'remaining':'Delta0Zunit now one unconditional actual quadratic patch/free2/four fixed-p-k fibers. Entire Delta0 exclusion/recognition, Z0finite1980, globalproper, Cu15480, L0finite9360, finiteexception34290, othercharts/forms, ASsufficiency/isomorphisms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ALL_CLOSED_DELTA_ZERO_Z_UNIT_FIRST_LC_AS_EMPTY_GLOBAL_PATCH_RANK2',time.monotonic()-st,flush=True)
    return canonical(out)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Delta0Zunit first LC exclusion and rank2 certificate mismatch'
