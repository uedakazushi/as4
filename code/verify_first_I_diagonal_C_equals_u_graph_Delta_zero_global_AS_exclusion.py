#!/usr/bin/env python3
"""All-closed Cu graph-Delta exclusion; glue to the entire regular A0D1 parent."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion import compute as compute202,CERT as BASE202
from first_I_diagonal_C_equals_u_graph_Delta_zero_low_minors import INPUT,actual_sources,fixed_low_rows,coprime_actual_minors

PROPER219='certificates/first_I_diagonal_A_zero_entire_proper_Delta_zero_Z_zero_kappa4_positive_unit_and_entire_Delta_all_closed_AS_empty_global_proper_Delta_unit.json.gz'
CZERO179='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CU203='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_graph_Delta_zero_all_closed_original_AS_empty_four_bounded_low_rows_two_k72_scalar_minors_global_all_C_Delta_unit.json.gz'
HELPERS=['first_I_diagonal_C_equals_u_graph_Delta_zero_low_minors','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute202();assert previous==archive(BASE202),'fresh202 WHOLE actualCu source/P/closedZ0 exclusion mismatch'
    for path in[PROPER219,CZERO179,CU203]:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    fixed=archive(INPUT);sources=actual_sources(previous);assert sources['all_actual_selected_original_Cu_sources_and_unit_denominators_exact'];low=fixed_low_rows(sources,fixed);assert low['all_four_full_positive_QQ_y_k_identities_exact'];minors=coprime_actual_minors(sources,low,fixed);assert minors['all_closed_Cu_graph_Delta_zero_original_AS_empty']
    assert archive(PROPER219)['entire_proper_Delta_is_AS_unit'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE202,PROPER219,CZERO179,CU203,INPUT]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'CU_GRAPH_DELTA_ZERO_ALL_CLOSED_ORIGINAL_AS_EMPTY_TWO_ACTUAL_K72_COPRIME_SCALARS_AND_GLOBAL_REGULAR_A0D1_ALL_C_DELTA_UNIT_COMPLETE',
        'scope':'FirstI diagonal originalmainPunitAS regular A0D1 parent, n!=-1,0,3 and retained n1/k0 exclusions, allclosed coefficient values/bothu/negativeNak. Cu=C=u with r=u², t=kappa²+1, graphDelta=(r-1)(t²-4)-2t. This graphDelta is NOT the determinant namedDelta in190. EntireCu graphDelta0ASempty. Withproper219 andC0179, graphDelta ASunit onALLC ofthisregularparent. No statement about other parent/forms or n0 families.',
        'fresh202_whole_original_Cu_Q_P_M_Z_sources_and_AS_exclusion_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_actual_Cu_graph_Delta_zero_physical_y_and_original_sources':sources,
        'fresh_four_low_actual_necessary_rows_fixed_positive_QQ_weights':low,
        'fresh_two_actual_adjugate_scalar_necessities_and_charzero_coprimality':minors,
        'all_closed_Cu_graph_Delta_zero_original_AS_empty':True,'entire_regular_A0D1_all_C_graph_Delta_is_AS_unit':True,
        'retained_entire_Cu_normalized_AS_envelope_bound_both_u_per_sign':15480,'retained_entire_proper_Z_zero_normalized_AS_envelope_bound_both_u_per_sign':1980,'retained_finite_exception_envelope_bound_both_u_per_sign':34290,
        'logical_bridge':'ActualCu202 originalnorm/minors/P sources and allCuZunit are freshly replayed WHOLE and fixedgoldmatched. OnactualgraphD=rC-R=0,C=t²-4,R=t²+2t-4: (tr-t-2)C-tD=8, soCunit andr=R/C,R=rCunit. AlloldCu physicalworkingunits includingK,V map by full exactr substitution; allCuZunit202 suppliesmappedZunit. C-2k=-CK/t unit. y=m*C*R/(t*(C-2k)) isactualASunit, NOT kappa rename; m=M=t(n+3r)-2(r-1). MapselectedownCu Nec13/12/8/11/3, notproper c-1-dividedsources. ReferenceactualMnorm mapsy3 withLC andconstant both provedunits. Positivezero-adic13/12 andmonic8/11/3 reductions plustrueyactions give8necessaryy<=2 rows. Fixed4x8univariatek weights fullynativegivefourlowrows k33,34,33,32. Twothree-rowmatrices (0,1,2)/(0,1,3) annihilate(1,y,y²); fulladjugate*Nec=det*1 identities proveactualscalarnecessity, allrawk98. OnlyprovedpurekASunitcontents k26 removed=>twoactualk72scalarnecessities. Their144x144Sylvestermatrix constructedfromeveryQQcoefficient hasdet704mod1009, alldenominatorsinvertible anddegreesretained=>charzeroresultantnonzero=>nocommonrootinANYcharzeroalgclosedextension. HenceCu graphD0ASempty. GlueproperD0empty219/C0empty179/allC=C0orCuorproper=>entireregularA0D1parent graphDunit. Bothuroots/negativeNaksign retained byoriginalCu sourcebridge. Cu15480/otherproperfilters andAS4classification remainOPEN.',
        'retained_verification_scope':'Fresh202WHOLE includes actual184 quadratic-module-derivednorm16minors/Pbridge, allM/Z maps andpositivek36P exclusion; literaloutputmatched202. Proper219/C0179/Cu203 are retained adoptedtheorems withallpinnedhashes, NOT wholeexecutionsagain. Newphysicalgraph/twowaymaps/unitdenominators/selectedNec/trueactions/fourfixedQQidentities/twofulladjugateidentities and144coefficientSylvesterdeterminant fullyindependentlyreplayed. OriginalCASstd/lift/finitefieldAnsatz/overbudgetweights notused asproof.',
        'resource_controls':'Stage120s/whole600s/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms/matrix2mcells. Actualoriginalkappa retained throughout physicalyunitrescaling. Sources2501products/maxy6,k99/64bits;fourlowidentities32products/maxy2,k100/2235bits;twominors68products/maxy2,k98/4393bits. Discovery192Dixon/289x192 matrix onlyweights; nooverbudgetCAS116identity or68224bitEuclid or>40000bitDixon adopted. Scalarcoprimality usesboundednumericcoefficientmatrix, not finiteclosedpointtesting.',
        'remaining':'Cu graphDelta0/allregularA0D1 C graphDeltaunit COMPLETE;entireCuASexclusion/recognition15480,wholeproperASrecognition/exclusion,Z0otherD!=0bound1980,L0finite9360/exception34290,ASsufficiency/isomorphisms/otherparents/charts/forms/semisimple-unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_CU_GRAPH_DELTA_ZERO_ALL_CLOSED_AS_EMPTY_GLOBAL_REGULAR_PARENT_ALL_C_DELTA_UNIT',time.monotonic()-st,flush=True)
    return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Cu graphDelta0/globalregularallC Deltaunit fixedcertificate mismatch'
