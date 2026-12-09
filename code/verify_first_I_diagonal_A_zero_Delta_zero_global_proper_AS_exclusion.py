#!/usr/bin/env python3
"""Entire proper Delta-zero AS exclusion, including the Z-zero boundary."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS import compute as compute214,CERT as BASE214
from verify_first_I_diagonal_A_zero_Delta_openZ_global_AS_exclusion import compute as compute218,CERT as BASE218
from verify_first_I_diagonal_A_zero_K_zero_all_closed_AS_exclusion import CERT as K192
from verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique import CERT as M193
from verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge import CERT as T194
from first_I_diagonal_A_zero_Delta_Z_zero_k4_positive_unit import Z_independent_Delta_unit_graphs,original_k4_sources,fixed_positive_k4_unit

WEIGHTS='research_inputs/first_I_diagonal_A_zero_Delta_zero_Z_zero_kappa4_positive_original_unit_weights.json.gz'
UNITS208='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_proper_Delta_zero_Z_zero_kappa4_positive_unit_and_entire_Delta_all_closed_AS_empty_global_proper_Delta_unit.json.gz'
HELPERS=['first_I_diagonal_A_zero_Delta_Z_zero_k4_positive_unit','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS','verify_first_I_diagonal_A_zero_Delta_openZ_global_AS_exclusion']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous214=compute214();assert previous214==archive(BASE214),'fresh214 entire Z0originalF/G/fiveminors/unitend/phasebound mismatch'
    for path in [K192,M193,T194,UNITS208,V212]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    graphs=Z_independent_Delta_unit_graphs();sources=original_k4_sources(previous214);assert len(sources['records'])==28 and sources['actual_physical_Z_Delta_Q_graph_identity_exact']
    fixed=fixed_positive_k4_unit(sources,archive(WEIGHTS));assert fixed['all_closed_proper_Delta_zero_Z_zero_original_AS_empty']
    previous218=compute218();assert previous218==archive(BASE218),'fresh218 entire Delta0Zunit original scalar AS exclusion mismatch';assert previous218['all_closed_entire_proper_Delta_zero_Z_unit_original_AS_empty']
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE214,BASE218,K192,M193,T194,UNITS208,V212,WEIGHTS]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_PROPER_DELTA_ZERO_ALL_CLOSED_ORIGINAL_AS_EMPTY_Z_ZERO_KAPPA4_POSITIVE_UNIT_AND_GLOBAL_PROPER_DELTA_AS_UNIT_COMPLETE',
        'scope':'FirstIdiagonaloriginalmainPunitAS,A0D1,properC(u-C)unit,ALLclosedDelta=(r-1)*((kappa²+1)²-4)-2*(kappa²+1)=0,ALLZ/bothu/negativeNak. EntireproperDelta0ASempty=>DeltaASunitonALLproperparent. Cuendpointnotclaimed.',
        'fresh214_whole_original_Z0_F_G_five_minors_and_intersection_sha256':hashlib.sha256(json.dumps(previous214,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh218_whole_original_Delta0Zunit_AS_exclusion_sha256':hashlib.sha256(json.dumps(previous218,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_all_proper_Delta_unit_graphs_independent_of_Z':graphs,'fresh_Z0_actual_physical_Delta_kappa4_original_scalar_sources_and_true_actions':sources,'fresh_fixed_original_positive_kappa4_unit_AS_exclusion':fixed,
        'all_closed_proper_Delta_zero_Z_zero_original_AS_empty':True,'all_closed_entire_proper_Delta_zero_original_AS_empty':True,'entire_proper_Delta_is_AS_unit':True,
        'retained_entire_Z_zero_normalized_AS_candidate_bound_both_u_per_sign':1980,'retained_entire_A_zero_finite_exception_envelope_bound_both_u_per_sign':34290,
        'logical_bridge':'OnDelta0,tR-(t+2)C=8=>Cunit,r=R/C;globalr/K/V/tunits implyR,k²+3,t²+t-4,C-2k,P3units independentlyofZ. OnZ0withp=rc,2p*(Cp-Rc)+R*Z=t*Q,whereQ=(2p-1)(p+1)R-4p²,R=k4+4k²-1. ThusQnecessary;214allZ0p,p+1,2p-1units=>actualkappamonic4,NOTassumeQconstantorR-2unit. Fresh214originalF/G/fiveactualellminors positively reduce to k<=3;truek powers0..3 give28necessarysources. Kproduct12physicalkappaASunits,kdegree32;K³degree96 remainsactualboundedkappa. PositiveQ4reduction andonlyprovedunitcontent removal givesactualunitT(p40k3). Fixed28-sourcefullQQidentitywithunivariatepweights=>T=0contradictsAS. ThusENTIREproperDelta0Z0ASempty. Fresh218WHOLEexcludescomplementDelta0Zunit=>ENTIREproperDelta0ASempty andDeltaASunitonALLproper. Bothu/negativeNakbyoriginalsourceglue,noCuendpointunitclaim. OldZ0count1980andfiniteexception34290 retained forotherDelta!=0ASparts.',
        'retained_verification_scope':'Fresh214WHOLE includesfresh213/205originalZ0Q/P/ellminors and exact phase multiplicity. Fresh218WHOLE includesfresh217/216/206globalDeltaZunitASexclusion. K192/M193/T194/208units/212Vretainedbyadoptedtheorems/allpinnedhashes,notwholeexecutionsagain. Allnewphysicalgraphs/Q4maps/denominators/trueactions/targetunitfactorization andfixedfullQQpositiveidentity independentlyreplayed. Finite-fieldrank197of204x658discoveryisnotproof.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualvariabledegree100/40000bits/100kterms/matrix2mcells. Actualoriginalkappa retained;K³degree96explicitandQ4nativeproductschecked. Discoverymatrix204x658/146472cells. No expanded high-degreeeliminant/auxiliarykappa renaming/chunking.',
        'remaining':'EntireproperDelta0ASempty/globalproperDeltaunit COMPLETE. WholeproperASexclusion/recognition,Cu15480/Z0otherDelta!=0bound1980/L0finite9360/exception34290/othercharts/forms/ASsufficiency/isomorphisms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_PROPER_DELTA_ZERO_ALL_CLOSED_AS_EMPTY_GLOBAL_PROPER_DELTA_UNIT',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireproperDelta0 global AS exclusion certificate mismatch'
