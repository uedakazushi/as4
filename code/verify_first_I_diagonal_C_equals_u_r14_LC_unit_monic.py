#!/usr/bin/env python3
"""Cu all-closed pure-k LC exclusions, global monic r14 and uniform fixed-k fibers84."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_C_equals_u_M_adic_coprime_finite_AS import compute as compute203,CERT as BASE203
from first_I_diagonal_C_equals_u_r14_LC_unit_monic import INPUT,two_closed_LC_units,monic_r14_and_true_r
CERT='certificates/first_I_diagonal_C_equals_u_r14_scalar_LC_cubic_quintic_closed_positive_units_global_monic_r14_true_r_action_fixed_kappa_fibers84.json.gz'
HELPERS=['first_I_diagonal_C_equals_u_r14_LC_unit_monic','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_C_equals_u_M_adic_coprime_finite_AS']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute203();assert previous==archive(BASE203),'fresh203 WHOLE actualCu Q/P/M/Z/plane minor/finite15480 mismatch'
    closed=two_closed_LC_units(previous,archive(INPUT));assert closed['all_closed_Cu_both_LC_k_factors_original_AS_empty'];frame=monic_r14_and_true_r(previous,closed);assert frame['all_full_monic_reconstruction_and_true_r_columns_exact']
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE203,INPUT]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'CU_ALL_CLOSED_R14_LC_CUBIC_QUINTIC_POSITIVE_UNIT_EXCLUSIONS_GLOBAL_MONIC_R14_FREE_BASE_AND_TRUE_R_ACTION_FIXED_KAPPA_AS_FIBERS84_COMPLETE',
        'scope':'FirstI diagonal originalmainPunitAS regular A0D1 C=u parent, allclosed coefficientvalues/eachoriginalkappa/bothu/negativeNak. Two203actualplaneNec F(r14,k36),G(r22,k48). Closed f3=k3+2k2+k+6 and f5=2k5+k4-2k3-4k2-4k+3 ALLCu ASempty, so bothASunits. Thisisnot graphDelta0restriction andnot generic k field argument.',
        'fresh203_whole_actual_original_Cu_and_finite15480_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_all_closed_cubic_quintic_LC_positive_QQ_original_scalar_identities':closed,'fresh_global_monic_r14_and_all14_true_r_columns':frame,
        'both_pure_k_LC_factors_are_AS_units_on_entire_Cu':True,'entire_Cu_fixed_kappa_normalized_AS_fiber_bound_both_u_per_sign':84,'retained_entire_Cu_finite_normalized_AS_envelope_both_u_per_sign':15480,
        'logical_bridge':'Fresh203WHOLE includesfresh202 originalCuQ/P/M/Z/fullZ0positiveASempty and globalM-adicquadratic/minors. ActualF/G necessaryallCu. FixedtwofullQQ[r,k] identities W0F+W1G-Q*f=1 individuallyforcubicf3/quinticf5. Entireclosedf=0allr/allconjugateembeddings ASempty=>f3,f5 ASunits. No NFblackboxorfinitepointtesting inproof. ActualF r14LC factors only k7*(k-1)^5*(k+1)*t*qminus*C3*f3*f5 timesnumeric, allpurekASunits. DivideactualF byLC=>globalmonicr14 overRk=QQ[k,purekworkingunits^-1,f3^-1,f5^-1], all15coefficients/fullmultiplyback/truer14columnsverified. Rk[r]/monicF freeRk14 bymonicdivision, BEFOREadditionalr-dependentASunitlocalizations; doNOTassume localizationpreservesrank14orunknownVnormunit. ActualASfixedk has<=14r roots, foreachractual203monicM3=>3m, nuniquefromm/t andphaseunique202, u²=r=>2u, total<=84/sign ALLclosedk. RetainwholeCu15480; notASsufficiency/recognition/isoclasscount/globalCuASempty.',
        'retained_verification_scope':'Fresh203WHOLE fixedmatched, includes202whole originalmodule-derivedsources/Z0exclusion, andactual203globalM-adicNec/minors/monicM3. NewtwofullQQpositiveunitidentities, allLCfactorizations/baseunitdenominators/15monicrcoefficients/14trueRcolumnsfullyindependentlynative. DiscoverySingularNFgcdonlyweights, notproof and no relianceonirreducibility forclosedpartidentity. No global221/proper whole rerun needed for thisCu statement.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/actualeachvariabledegree100/40000bits/100kterms/matrix2mcells. Twoactualpositiveidentities8nativeproducts/maxr35,k52/2828bits; noactualkappa rename or coefficientchunking. Formalmonicdivision/freebase/fiberargument auditsdistinguishunknownparameterunitnorms. WholeCuHS/PunitCAS120stallsnotproof andnotextended.',
        'remaining':'Cu bothclosedpurekLCfactors ASempty/globalmonicr14/freebase/trueR/fixedk84 COMPLETE. EntireCuASexclusion/recognition15480/properAS/graphDeltaotherparts/ASsufficiency/isomorphisms/otherparents/forms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_CU_ALL_CLOSED_R14_LC_UNIT_GLOBAL_MONIC_R14_TRUE_R_FIXED_KAPPA_FIBERS84',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Cu allclosedglobalr14LCunit/monic/fibers84 fixedcertificate mismatch'
