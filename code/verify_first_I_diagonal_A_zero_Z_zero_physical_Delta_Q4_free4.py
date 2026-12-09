#!/usr/bin/env python3
"""Entire proper Z-zero physical Delta-unit Q4 coordinate, free rank4 and all actual scalar sources."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS import compute as compute214,CERT as BASE214
from first_I_diagonal_A_zero_Z_zero_physical_Delta_Q4_free4 import graphs_and_scalar_frames
PROPER219='certificates/first_I_diagonal_A_zero_entire_proper_Delta_zero_Z_zero_kappa4_positive_unit_and_entire_Delta_all_closed_AS_empty_global_proper_Delta_unit.json.gz'
CERT='certificates/first_I_diagonal_A_zero_entire_Z_zero_physical_Delta_Q4_AS_unit_free_rank4_all7_scalar_sources_28_true_kappa_actions_fixed_p_Q4_fibers16.json.gz'
HELPERS=['first_I_diagonal_A_zero_Z_zero_physical_Delta_Q4_free4','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_Z_zero_k30_multiplicity_finite_AS']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute214();assert previous==archive(BASE214),'fresh214 WHOLE actualZ0F/G/fiveminors/phasebound mismatch'
    proper=archive(PROPER219);assert proper['entire_proper_Delta_is_AS_unit']
    for p,h in proper['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    fresh=graphs_and_scalar_frames(previous);assert fresh['all_full_positive_original_scalar_and_true_kappa_reconstructions_exact'];assert fresh['global_free_kappa_rank_over_p_q_unit_base_before_extra_AS_filters']==4
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE214,PROPER219]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'ENTIRE_PROPER_Z_ZERO_PHYSICAL_DELTA_Q4_AS_UNIT_GLOBAL_FREE_KAPPA_RANK4_ALL7_SCALAR_SOURCES_28_TRUE_ACTIONS_FIXED_P_Q4_FIBERS16_COMPLETE',
        'scope':'FirstI diagonal originalmainPunitAS regularproperA0D1, ALLclosedZ=0/ALLDelta/bothu/negativeNak. q=Q4=(2pc/t)*Delta isphysicalASunit by219globalproperDeltaunit, not justDelta0 andnotarbitrarykappa storage. Cuendpointnotclaimed. Actualkapparetained.',
        'fresh214_whole_original_Z0_Q_P_scalar_and_phase_bound_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_entire_Z0_physical_Delta_Q4_unit_graph_free4_and_original_scalar_frames':fresh,
        'entire_proper_Z_zero_physical_Q4_is_AS_unit':True,'entire_proper_Z_zero_fixed_p_physical_Q4_normalized_AS_fiber_bound_both_u_per_sign':16,'retained_entire_proper_Z_zero_finite_AS_envelope_both_u_per_sign':1980,'retained_entire_A_zero_finite_exception_envelope_both_u_per_sign':34290,
        'logical_bridge':'Fresh214WHOLE fixedmatched includes213/205originalZ0Q/P/ellsource/unitgates and allphase<=2 bound. Retained219globalproperDeltaunit/allpins, notwhole219rerun. DefineC=t²-4,R=t²+2t-4,Z=2p²k²+2pc+(p-1)t,Delta*c=Cp-Rc,d=(2p-1)(p+1),Q4=d*(k4+4k2-1)-4p². FULLphysical tQ4-2p(Cp-Rc)=RZ, soENTIREZ0 q=Q4=(2pc/t)Delta ASunit. BaseB=QQ[p,q,(p(p+1)(2p-1)q)^-1], actualgraphQ4-q monickappa4 dividingknownunitd. ItsconstantNOTassumedunit; unknownkappanormnotinverted. B[k]/H freeB4beforeotherkappaworkingunitfilters. Original214scalarF/G andfiveactualellminors allpositivelyreducek<=3;truek0..3give28necessaryframes withonlybaseunitdenominators. Fullsubtraction/multiplybackscomputedbeforehashingintermediatefractions; finalfractions/weightsretained. TrueKall4columns verified. Forfixedp,q atmost4k,old205/214actualellquadraticLCASunit=>atmost2ell,otherphysicalparams/phaseunique and2u=>16/sign. Keeps1980entireZ0,notASsufficiency/globalZ0empty/isoclasses. NoD0onlyR,k²+3,P3,C-2kunittransfer.',
        'retained_verification_scope':'Fresh214WHOLE fixedmatched includesfresh213/205actualZ0sources andexactphasebound. Proper219globalDeltaunit isretainedadoptedtheorem/allpins, notwhole219again. AllnewphysicalQ4unitgraph/monic4/final7sources28actions/baseunitdenominators/trueK4columns computedfullynative; intermediatesonlyhashafterfullcompute. Nofinitepoints/charpGBinproof.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms/matrix2mcells. Physicalqoriginalkdegree4,pdegree2: EVERYpolynomialguard4dq+dk<=100,dp+2dq<=100 inadditionindividualdegrees. Prototype3794products/maxp33,q10,k38/originalkweight41,pweight33/81bits; no kappa rename/chunking. ExtraASfiltersmaylocalizefinitealgebraandarenotclaimedtopreservefree4.',
        'remaining':'EntireproperZ0Q4ASunit/free4/all7scalar28trueactions/fixedpQ4fibers16 COMPLETE. WholeproperZ0ASexclusion/recognition1980/Cu15480/wholeproper/L09360/exception34290/ASsufficiency/isomorphisms/otherparents/forms/semisimple-unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_ENTIRE_PROPER_Z_ZERO_PHYSICAL_DELTA_Q4_UNIT_FREE4_ALL_SCALARS_TRUE_K_FIXED_P_Q4_FIBERS16',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'entireproperZ0physicalQ4unit/free4 fixedcertificate mismatch'
