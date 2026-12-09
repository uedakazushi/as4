#!/usr/bin/env python3
"""Original Punit AS classification on the source rank open without LMGH.

Allclosed proof uses the written torsionfree P-localized quotient lemma.
Fresh original1132/471/330 minors on exact H0/G0 points prove a strict
extension of the old open.120s stages/600s/2GiB; no fullAS4 claim.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from first_I_diagonal_Plocalized_original_coverage_seeds import run as seeds
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_Plocalized_original_coverage_without_LMGH.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);path='certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz';old=archive(path)
    for p,sha in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    constructed='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz';cs=archive(constructed)
    for p,sha in cs['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    assert len(old['delta1132_definition']['source_columns'])==len(old['delta1132_definition']['packed_degree4_monomial_rows'])==1132;assert len(old['delta471_definition']['monomial_row_indices'])==len(old['delta471_definition']['source_column_indices'])==471;assert len(old['beta330_definition']['source_column_indices'])==330;assert old['all_closed_U_threeL_necessary']and old['all_closed_U_conditional_necessary_algebra_finite_flat24'];flat=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');assert flat['abstract_constructed_coefficient_cover_finite_flat12']and flat['all_closed_original_necessary_equations_on_each_constructed_cover'];rr=seeds();assert rr['source_open_meets_old_D_zero'];by={p['old_P_divisor_component']:p for p in rr['seeds']};assert by['H']['all_three_nonzero']and by['G']['all_three_nonzero'];assert [by['H'][f]for f in['fresh_original1132minor','fresh_original471minor','fresh_original_boundary330minor']]==[133,533,142];assert [by['G'][f]for f in['fresh_original1132minor','fresh_original471minor','fresh_original_boundary330minor']]==[715,981,922]
    # Exact finite-flat collision example: the module identity survives the
    # intersection even though the special fiber is a dual-number algebra.
    s=sp.Symbol('s');MP=sp.Matrix([[-s,0],[1,0]]);I=sp.Matrix([0,1]);assert MP*I==sp.zeros(2,1);X=sp.Matrix([[0,0],[1,s]]);assert X*X-s*X==sp.zeros(2,2);assert X.subs(s,0)!=sp.zeros(2,2)and X.subs(s,0)**2==sp.zeros(2,2)
    pins=[path,constructed,'code/first_I_diagonal_Plocalized_original_coverage_seeds.py','code/first_I_diagonal_original_finite_source.py','code/verify_first_I_diagonal_indexed_closed_coverage_open.py','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_xy_one_tau_line_minor.json.gz','certificates/first_I_simple_xy_one_generic_exhaustion.json.gz','research/proofs/FIRST_I_DIAGONAL_CLOSED_EMBEDDING_P_DIVISOR_AND_COVERAGE_OPEN.tex','research/proofs/FIRST_I_DIAGONAL_ALL_CONSTRUCTED_PUNIT_AS.tex']
    out={'status':'ALL_CLOSED_ORIGINAL_DIAGONAL_PUNIT_AS_CLASSIFICATION_ON_INDEXED_RANK_OPEN_WITHOUT_LMGH_INVERSION','base_open':'t*(n+1)*(n-3)*(t2-4)*delta1132(n,t)*delta471(n,t)*beta330(n,t)!=0','original_delta1132':old['delta1132_definition'],'original_delta471':old['delta471_definition'],'original_beta330':old['beta330_definition'],'removed_old_condition':'LMGH!=0;the t2-4 and n/t structural domain conditions are retained.','new_torsionfree_localization_lemma':'For finite torsionfree A over integralB, quotientC=A/I,if dim_K I_K<=m and(I_K)_P=0,then P^m I=0 by CayleyHamilton and torsionfreeness.HenceA_P=C_P.No disjointness or whole-algebra CRT is required.','source_application':'The old polynomial1133/472 upper bounds and actual1132/471/330 minor lower bounds imply threeL necessity and finiteflat24 for the conditional affine necessary algebra without invoking LMGH. The original embedded finiteflat12 constructed cover gives quotientC. GenericPunit scheme equality gives(I_K)_P=0,dimI_K12. ThusP12I=0 and A_P=C_P over the whole displayed rank open.','exact_nonreduced_collision_example':{'A':'QQ[s,x]/(x2-sx)','C':'QQ[s],x->0','P':'x-s','P_times_kernel_exact_zero':True,'s0_fiber_nonzero_squarezero_x':True,'A_P_equals_C_P':True},'fresh_original_old_divisor_seeds':rr,'strict_extension_points':'Exact rational H0 point(-17/5,14/5) and proper QQsqrt2 G0 point(5/4,sqrt2/2) have all three original source minors nonzero although oldD=0.','AS_and_full_group_logic':'The allclosed constructed targetAS iff individualPunit theorem makes the entire original Punit candidate scheme AS on this rank open. All full graded-isomorphisms and AutGm/no nonidentityunipotents follow. At oldPdivisor points the Punit fiber need not have length12 or12 geometric points.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Outside the three source-minor open original candidate exhaustion remainsOPEN.','L0/M0 sampled selected-minor zeros are not non-AS assertions.','UnconstructedPzero strata, other parameters/forms and completeAS4 remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS original Punit AS classification on rank open without LMGH','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'P-localized original coverage certificate mismatch'
