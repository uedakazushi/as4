#!/usr/bin/env python3
"""Exclude all proper Delta=0,Z-unit AS points by two original scalar identities."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Delta_zero_finite_AS import compute as compute217,CERT as BASE217
from verify_first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2 import CERT as BASE216
from first_I_diagonal_A_zero_Delta_openZ_global_two_positive_units import original_scalar_sources_and_unit_bridges,fixed_two_scalar_identities

UWEIGHTS='research_inputs/first_I_diagonal_A_zero_Delta_zero_Z_unit_all_scalar_positive_U_weights.json.gz'
DWEIGHTS='research_inputs/first_I_diagonal_A_zero_Delta_zero_Z_unit_linear11_LC_zero_positive_base_unit_weights.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_proper_Delta_zero_Z_unit_all_closed_two_positive_scalar_identities_global_Delta_unit_on_Z_unit.json.gz'
HELPERS=['first_I_diagonal_A_zero_Delta_openZ_global_two_positive_units','first_I_diagonal_A_zero_Delta_zero_coprime_scalar_finite_AS','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Delta_zero_finite_AS','verify_first_I_diagonal_A_zero_Delta_openZ_first_LC_unit_rank2']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute217();assert previous==archive(BASE217),'fresh217 entire properDelta finite source/216 replay mismatch';old216=archive(BASE216)
    assert hashlib.sha256(json.dumps(old216,sort_keys=True,separators=(',',':')).encode()).hexdigest()==previous['fresh216_whole_original_LC_closed_AS_exclusion_rank2_source_replay_sha256']
    sources=original_scalar_sources_and_unit_bridges(old216);fixed=fixed_two_scalar_identities(sources,archive(UWEIGHTS),archive(DWEIGHTS));assert fixed['all_closed_entire_proper_Delta_zero_Z_unit_original_AS_empty']
    assert previous['all_closed_entire_proper_Delta_zero_normalized_AS_bound_both_u_per_sign']==3400
    assert old216['retained_entire_Z_zero_normalized_AS_bound']==1980 and old216['retained_entire_A_zero_finite_exception_envelope_bound']==34290
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE217,BASE216,UWEIGHTS,DWEIGHTS]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_PROPER_DELTA_ZERO_Z_UNIT_ALL_CLOSED_ORIGINAL_AS_EMPTY_GLOBAL_DELTA_AS_UNIT_ON_PROPER_Z_UNIT_COMPLETE',
        'scope':'First I diagonal original mainPunitAS,A0D1,proper C(u-C)unit,ALLclosed Delta=0,Z nonzero/bothu/negativeNak. Entire proper Delta0Zunit AS empty=>Delta is AS unit on all proper Zunit. No claim Delta unit on Z0 or Cuendpoint.',
        'fresh217_whole_finite_delta_source_and_216_replay_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_actual_primitive_h_linear_sources_six_scalars_and_physical_low_P_unit_bridges':sources,'fresh_two_original_fixed_full_QQ_scalar_identities_and_entire_AS_exclusion':fixed,
        'all_closed_entire_proper_Delta_zero_Z_unit_original_AS_empty':True,'proper_Z_unit_Delta_is_AS_unit':True,'all_closed_entire_proper_Delta_zero_normalized_AS_bound_both_u_per_sign':1980,
        'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_sign':34290,
        'logical_bridge':'Fresh217WHOLE includes fresh216WHOLE/J0closedASexclusion/free2/originalHps. Regenerate original primitive H3/11/2/5/6/P hlinear rows from that fresh-matched216 output. Common L necessary without inverse(3k+7)/(3k+1). Lower actualP-unit T37 from P-Nec5 and2Nec11 by only adopted unit division. Six actual scalar wedges are necessary. First fixed full QQ identity sum6WiFi=U; raw bridge GammaU=a1*T37-T37_hcoef*Nec11 forcesa1=0 atAS,thena0=0. Second fixed full QQ identity sum4Vi[a1,a0,H_L5,F_H3L]=D;D is checked product17baseASunits=>contradiction. Thus every Delta0Zunit AS eliminated,notjustgeneric/modpoints. Delta unit on properZunit. EntireproperDelta0 AS liesinoldZ0finite1980. ExtraDelta0Zunit1420envelope of217 now AS empty,so old34290 finiteexception envelope again suffices and outsideit Delta is nonzero. Old35710 enlarged envelope remains valid but superseded as an AS support bound.',
        'retained_verification_scope':'Fresh217WHOLE equals fixedgold,includingfresh216WHOLEandfresh206WHOLE. Reload216source is identical to whole fresh216 by full canonical SHA comparison. Every new primitive/source/unit/Pbridge/scalar and both fixed original QQ identities recomputed,not discovery matrices. Old212V/208units/214Z0and34290 retained through exact earlier theorems/allpins,not their whole reruns again.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/matrix2mcells. Both full original p/k identities use k<=100; discovery U membership6products/maxp12k100/13340bits,closedunit4products/maxp12k100/10280bits. Original kappa retained,no expanded large eliminant or renaming/chunking.',
        'remaining':'ProperDelta0Zunit empty/Deltaunit onproperZunit COMPLETE. ProperDelta0Z0 still finite1980 andnot excluded. WholeproperASrecognition/exclusion/Z0/Cu15480/L0finite9360/exception34290/othercharts/forms/ASsufficiency/isomorphisms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_PROPER_DELTA_ZERO_Z_UNIT_ORIGINAL_AS_EMPTY_DELTA_UNIT_ON_Z_UNIT',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireproperDelta0Zunit AS exclusion certificate mismatch'
