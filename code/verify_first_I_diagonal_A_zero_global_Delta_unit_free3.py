#!/usr/bin/env python3
"""All proper actual Q/P sources over the Delta-unit kappa graph base, free rank three."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Delta_zero_global_proper_AS_exclusion import compute as compute219,CERT as BASE219
from verify_first_I_diagonal_A_zero_global_t_V_free6 import CERT as BASE215
from first_I_diagonal_A_zero_global_Delta_unit_free3 import global_free3

CERT='certificates/first_I_diagonal_A_zero_global_proper_Delta_unit_actual_kappa_graph_base_hypersurface_free_rank3_all90_Q_all16_Nec_P_true_n_action.json.gz'
HELPERS=['first_I_diagonal_A_zero_global_Delta_unit_free3','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Delta_zero_global_proper_AS_exclusion','verify_first_I_diagonal_A_zero_global_t_V_free6']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous219=compute219();assert previous219==archive(BASE219),'fresh219 entire properDelta0 AS exclusion mismatch';assert previous219['entire_proper_Delta_is_AS_unit'];previous215=archive(BASE215)
    for p,h in previous215['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    old=previous215['fresh_global_actual_t_V_graph_free6_original_sources_and_true_actions'];new=global_free3(old);assert len(new['actual_all15_rank3_quadrics'])==15 and len(new['actual_all16_rank3_parameter_necessities'])==16 and len(new['actual_true_n_rank3_actions'])==3
    assert new['native_max_original_kappa_weighted_degree_budget']<=100 and new['all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_t_V']==6
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE219,BASE215]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'GLOBAL_PROPER_DELTA_UNIT_ACTUAL_KAPPA_LINEAR_GRAPH_BASE_HYPERSURFACE_FREE_RANK3_ALL90_Q_ALL16_NEC_ACTUAL_P_TRUE_N_ACTION_AND_UNIFORM6_FIBERS_COMPLETE',
        'scope':'FirstIdiagonal originalmainPunitAS A0D1,properC(u-C)unit,ALLclosed/ALLZ/bothu/negativeNak. GlobalproperDeltaunit219 andglobalt/Vunits retained. Actual kappa=k is kept with full linear graph;new free3 over base hypersurface is necessary structure,notASsufficiency/globalproperASempty. Cuendpoint notcoveredby6fiber bound.',
        'fresh219_whole_entire_proper_Delta_AS_exclusion_sha256':hashlib.sha256(json.dumps(previous219,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'retained215_full_all_original_Q_P_free6_and_pinned_inputs_sha256':hashlib.sha256(json.dumps(previous215,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_global_actual_Delta_unit_kappa_graph_rank3_original_Q_P_sources_and_true_n_action':new,
        'all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_t_V':6,'retained_all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_V':36,
        'retained_entire_Z_zero_normalized_AS_bound':1980,'retained_entire_A_zero_finite_exception_envelope_bound':34290,
        'logical_bridge':'LetD=Delta=(r-1)(t²-4)-2t,U=t((t-2)r+(t-1)(t+2)),N=U+v,F=Dk-N,Q2=k²-t+1. GlobalproperDunit219 allowsk=N/D. FullactualidentityD²Q2-F(Dk+N)=G=N²-(t-1)D² makes originalQ2/lineargraph equivalent to basehypersurfaceG=0. OverB=QQ[r,c,t,v,(r*t*(t-1)*v*D)^-1]/G,old215correctedmonicn3 pulls back to a monicn3,soB[n]/HfreeB rank3basis1,n,n². Everyold215fulloriginal90phaseQcoefficient/all16Nec/actualPunit mapped by full positive actual linear k-graph identities;all denominators only baseASunits,all results n<=2/k=0. True n-action all3basis checked by positive monicn3 division. Actualk retained in graph proofs,notrenamed. kscalar²-(t-1)=G/D²;inversek=N/((t-1)D)modG without assuming unknownN/normunit. Remainingoriginalworkingunits/Nec/Punit andbaseG still filters. Fixedr,c,t,V=>uniquek*atmost3n*uniquephase*2u=6/sign;fixedr,c,V old6k*3n*2u=36 retained. Notisoclasses/ASexistence.',
        'retained_verification_scope':'Fresh219WHOLE equalsgold,includingfresh214and218whole. Old215all90Q/16Nec/P/free6/originalsource provenance retained by adopted theorem/allpinnedhashes and whole fixed output,NOTwhole215/193/194 rerun in this verifier. Allnew D-graph/Q2-base equivalence/monicn3/every90coefficient/16Nec/P/trueN mapping fullnativeexact;intermediate graph identities computed before their hashes are checked/stored. No point sampling or unknown norm inversions.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/matrix2mcells. EVERYnew native polynomial also originalkappa weight2dt+6dv+dk<=100 andoriginalrweightdr+dv<=100;prototype max54. Actualkappa kept in full graphs,no auxiliary renaming/chunking.',
        'remaining':'GlobalproperDunit actualgraph/free3/all90Q-16Nec-P/trueN/uniform6fibers COMPLETE. WholeproperoriginalASexclusion/recognition and finite34290/Z0/Cu/L0 classification,ASsufficiency/isomorphism/othercharts/forms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GLOBAL_PROPER_DELTA_UNIT_KAPPA_GRAPH_FREE3_ALL_Q_P_AND_UNIFORM6_FIBERS',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'globalproperDeltaunit actualkappa free3 certificate mismatch'
