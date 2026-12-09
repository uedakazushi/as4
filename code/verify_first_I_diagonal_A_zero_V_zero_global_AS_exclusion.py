#!/usr/bin/env python3
"""Entire V-zero AS exclusion by full positive identities and coprime annihilators."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P import compute as compute201,CERT as BASE201
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import FIELDS,source11,inverse_c_sources,two_annihilators

INPUT='research_inputs/first_I_diagonal_A_zero_V_zero_global_two_positive_P_ann20_ann21_weights.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
Q208='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
Z205='certificates/first_I_diagonal_A_zero_entire_VZ_zero_all_closed_ell_adic_coprime_finite_AS_bound_11460.json.gz'
O206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
CU203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute201();assert previous==archive(BASE201),'full fresh201 original Q/P sources and all50 closed exclusions mismatch'
    for path in [Q208,Z205,O206,CU203]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    fixed=archive(INPUT);s=source11(previous);inverse=inverse_c_sources(previous,s);positive=two_annihilators(inverse,fixed)
    z=archive(Z205)['fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2'];o=archive(O206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound'];cu=archive(CU203)['fresh_two_coprime_actual_parameter_minors_and_global_monic_M3']
    assert z['all_closed_proper_Z_zero_V_unit_normalized_AS_candidate_bound_both_u_per_Nak_sign']==10976
    assert o['all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_Nak_sign']==16830
    assert cu['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480
    envelope=10976+16830+15480;assert envelope==43286
    pins=[BASE201,INPUT,FIELDS,Q208,Z205,O206,CU203]+['code/'+h+'.py'for h in HELPERS]
    assert time.monotonic()-st<600;signal.alarm(0)
    out={'status':'ENTIRE_V_ZERO_ALL_CLOSED_ORIGINAL_AS_EMPTY_GLOBAL_V_AS_UNIT_FINITE_EXCEPTION43286_COMPLETE',
        'scope':'FirstIdiagonaloriginalmainPunitAS,A0D1,n!=-1,0,3,regularu,kappa=i*k,k2!=1,ALLC/allclosed/bothuroots/negativeNak. EntireV0ASempty;globalVunitonwholeA0parent. WholeAS4classificationSTILLOPEN.',
        'fresh201_full_all_closed_50_exclusions_M_adic_actual_Q_P_maps_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_original_Q11_M2_then_c4_positive_reduction_and_M_elimination':s,
        'fresh_actual_inverse_c_three_necessary_sources_and_actual_P_unit':inverse,
        'fresh_two_full_charzero_positive_P_annihilators_and_modular_coefficient_resultant':positive,
        'all_closed_entire_V_zero_original_AS_empty':True,'entire_A_zero_parent_V_is_AS_unit':True,
        'refined_entire_closed_VZ_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':10976,
        'refined_entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_Nak_sign':envelope,
        'logical_bridge':'Fullfresh201replayretainsoriginalQ/P,all50closedASexclusions,R/H/base,actualparameterPunit,CuV0empty191andC0empty179. Newsource11purec4k88ispositivefromactualregularizedQ11throughmonicM2/c4andH. DerivedR1/R0/EareASunitsbyR/Handm/c/Qunits,gcd1. Actualv=1/c,NOTkrename. Pullbackoriginalbasebyv3E2andremoveprovedunitcontentk31=>v3k63necessity. Othernecessitiesv1k33andv4k88,actualPunitT=v4k68. TwoFULLQQ[v,k]identitiessumW_iF_i=ann_d(k)*T*v*(v-1),d20/21,implybothannzero. Full41squareSylvestercoefficientmatrixhasdet837mod1009;allQQcoefficientdenominatorsinvertible=>char0resultantnonzero=>nocommonrootinanychar0algclosedfield. ContradictionEVERYclosedphysicalV0AS;notmodularpointsampling. Cu/C0retainedemptyglueALLC,negativeNak/bothucovered. ThusVglobalASunit. 205Z0Vunitbound10976nowcoversentireVZ;203Cu15480+206badleading16830+10976=43286finiteexceptionenvelope,notwholeA0AScount.',
        'retained_verification_scope':'Fresh201WHOLEequalsoldgold. Newfullsource11derivation/inversecmap/unitcontents/nativepositiveweights/allcoefficientSylvestermatrixrecomputed. Retained208qplusglobalunitand203/205/206finiteboundscheckedbytheorems/fixedgolds/allpinnedhashes;theirWHOLEexecutionsnotrerunhere. Nooldgold/helperchanged. DiscoveryDixon1312x1333rank1288isnotpartoffixedproof;QQidentitiesandexactmodularcoefficientdeterminantareindependentlyreplayed.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/matrix2mcells. Actualphysicalv=1/c,notrenamek/chunking. Source11maxm,c,k3,5,94;inversebasev6k94;twoidentitiesv12k100/5648bits;Sylvester41square. NoQQBezoutcoefficientsbeyond40000bitscalculatedorassumed.',
        'remaining':'GlobalVunitandentireV0ASemptyCOMPLETE. EntireZ0finite10976/L0finite9360/wholeA0finiteEXCEPTIONenvelope43286stillneedASexclusion/recognition/isomorphism;outsideenvelopepropercurve/othercharts/forms/semisimpleandunipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_V_ZERO_ALL_CLOSED_AS_EMPTY_GLOBAL_V_UNIT_EXCEPTION43286',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireV0globalASexclusion certificate mismatch'
