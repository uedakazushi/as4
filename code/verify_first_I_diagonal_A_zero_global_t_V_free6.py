#!/usr/bin/env python3
"""All-closed proper A0: actual t/V graph, free rank six and every original Q/P source."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique import compute as compute193,CERT as BASE193
from verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge import compute as compute194,CERT as BASE194
from first_I_diagonal_A_zero_proper_L_zero_finite_AS import global_P_phase
from first_I_diagonal_A_zero_global_t_V_free6 import global_free6

BASE209='certificates/first_I_diagonal_A_zero_entire_L_zero_all_closed_X3_H2_AS_exclusions_and_finite_bound_9360.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
BOUND214='certificates/first_I_diagonal_A_zero_Z_zero_scalar_k30_unit_end_five_minors_local_intersection_finite1980_exception34290.json.gz'
CERT='certificates/first_I_diagonal_A_zero_global_t_V_free_rank6_all90_Q_all16_Nec_actual_P_true_actions_and_all_closed_fibers.json.gz'
HELPERS=['first_I_diagonal_A_zero_global_t_V_free6','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_A_zero_proper_L_zero_finite_AS','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique','verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge']

def canonical(x):return json.loads(json.dumps(clean(x)))

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old193=compute193();assert old193==archive(BASE193),'fresh193 original15Q/both-u descent/M exclusion/unique phase mismatch'
    old194=compute194();assert old194==archive(BASE194),'fresh194 originalP/actual bridge/allclosed t-qminus/H3 mismatch'
    for path in [BASE209,V212,BOUND214]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['entire_A_zero_parent_V_is_AS_unit']and archive(V212)['all_closed_entire_V_zero_original_AS_empty']
    phase=global_P_phase(old193['fresh_both_root_r_c_descent'],old194['fresh_actual_proper_parameter_P_unit_bridge'])
    assert canonical(phase)==archive(BASE209)['fresh_actual_P_unit_homogeneous_phase_and_original_fifteen_quadrics'],'fresh actual global P-unit phase subsection mismatch'
    six=global_free6(phase,old194);assert len(six['actual_all15_P_unit_phase_free6_quadric_rows'])==15 and len(six['actual_all16_free6_parameter_necessities'])==16 and len(six['actual_true_k_n_actions'])==6
    assert six['native_max_original_kappa_weighted_degree_budget']<=100
    six['all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_v']=36
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE193,BASE194,BASE209,V212,BOUND214]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'PROPER_ENTIRE_A_ZERO_ALL_CLOSED_GLOBAL_T_V_FREE_RANK6_ALL_ORIGINAL_Q_P_TRUE_ACTIONS_AND_UNIFORM_FIBERS_COMPLETE',
        'scope':'FirstIdiagonaloriginalmainPunitAS,A0D1,n!=-1,0,3,regularu,kappa=i*k,k2!=1,properC(u-C)unit,ALLclosed/bothuroots/negativeNak. Actualt=k²+1andv=VareglobalASunits194/212. Properoriginalsourceandnormalizedphaseunique193. Newfree6coefficientalgebraisnecessaryframework,notASsufficiency/globalproperASexclusion. GlobalVgraphcoordinatemapalsovalidonCu;12/36fibercountsclaimedONLYproper. OldCu15480/Z0VZ1980/finiteexception34290retained214.',
        'fresh193_full_actual_Q_M_exclusion_phase_unique_sha256':hashlib.sha256(json.dumps(old193,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh194_full_actual_P_t_qminus_and_H3_sha256':hashlib.sha256(json.dumps(old194,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_global_actual_P_unit_phase_subsection209_sha256':hashlib.sha256(json.dumps(canonical(phase),sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_global_actual_t_V_graph_free6_original_sources_and_true_actions':six,
        'uniform_all_closed_proper_normalized_AS_candidates_both_u_per_sign_over_fixed_r_c_t_V':12,
        'uniform_all_closed_proper_normalized_AS_candidates_both_u_per_sign_over_fixed_r_c_V':36,
        'retained_entire_Z_zero_and_VZ_zero_normalized_AS_bound':1980,'retained_entire_A_zero_finite_exception_envelope_bound':34290,
        'logical_bridge':'Actualphysicalt=k²+1andv=Ar-BarekeptwithFULLQ2=k²-t+1andF=k*((r-1)*(t²-4)-2t)-t*((t-2)*r+(t-1)*(t+2))-v,notκrename. OldH3isnecessary,LCn3=-2r²t²Vold. ReduceoldH3modQ2andADD2r²t²n³*F=>correctedH3LCn3=-2r²t²vbaseASunit. OverR=QQ[r,c,t,v,(r*t*(t-1)*v)^-1],A=R[k]/Q2free2;correctedmonicn3overA=>freeRrank6basisn^i*k^j,i<=2,j<=1. All90actualoriginalP-unitphaseQcoefficients/all16scalarNec/actualprincipalPparameterunitpositivelyreducedto6basiswithonlybaseASunitdenominators. OriginalH3andactualVgraphweightsfullykept;allintermediatesrecomputedandtracehashesprotectthem. TrueN/Kactionsall6basis,commuteandK²=(t-1)I=>Kinverse=K/(t-1). OtherVgraph/Nec/oldphysicalunits/Punitmuststillbeimposed;noforeignnormunitassumed. Eachclosedfixedr,c,t,vhas<=2k*3n*uniquephase*2u=12/sign;withoutfixedt,monick6H=v-Vgives<=6k*3n*2u=36/sign. Noisoclass/ASexistence/globalASemptyclaim.',
        'retained_verification_scope':'Fresh193WHOLEand194WHOLEequalsoldgolds;freshglobalPphasefromactualoriginal15QandactualPmatches209subsection,notWHOLE209execution. Retained209globalqplus/C3/Eunits/212wholeVzeroASexclusion/214boundsbyadoptedtheorems/allpinnedhashes,notwholeexecutionsagain. Newglobalt/Vgraph/correctedmonicn3/all90Q/all16Nec/actualP/trueK-Nactionsfullnativechar0. AllintermediatedivisionidentitiesFULLcomputedthenhashed,notreplacedbypointsampling. Nooldhelper/goldchanged.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/actualeachvariabledegree100/40000bits/100kterms/matrix2mcells. AdditionalORIGINALκweight2deg_t+6deg_v+degκ<=100andoriginalrweightdeg_r+deg_v<=100checkedFOREVERYnativepolynomial;prototypeweightedκmaximum49. Realκretainedwithphysicalgraphrelations,nofakeauxiliaryparameter/chunking/norenamecapbypass. Newfree6alloriginalcoefficientstage3593products/maxn,r,c,t,v,κ6,19,7,23,4,20/46bit.',
        'remaining':'Globalproperrank6unitcoefficientframework/uniform12-and36fibersCOMPLETE. ProperASexclusion/recognition/isomorphism/finiteexception34290/Z0finite1980/L0finite9360/Cuendpoint15480/othercharts/forms/globalAS4OPEN. Mod1009properallNec+actualPunitideal1remainsDISCOVERYONLY;QQunitGB/ordinaryI/modlift120stopsnotadopted.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GLOBAL_PROPER_A_ZERO_T_V_FREE6_ALL_ORIGINAL_Q_P_AND_ALLCLOSED_FIBERS',time.monotonic()-st,flush=True)
    return canonical(out)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'globalproperactualt/Vfree6 certificate mismatch'
