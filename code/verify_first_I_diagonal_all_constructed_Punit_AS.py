#!/usr/bin/env python3
"""All allowed closed diagonal constructed points: AS iff individualPunit.

New exact quantum-parent/cofactor identities and a scalar Frobenius
radical argument remove the last finite residue. Originalcandidate
exhaustion and completeAS4 remain open. Native100/40000bits,
scalar1600/250000bits,120s stages/600s/2GiB.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly
from first_I_diagonal_remaining_quantum_parent_Koszul_witnesses import run as quantum
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);previous='certificates/first_I_diagonal_constructed_AS_finite_residue.json.gz';old=archive(previous)
    for p,sha in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    witness=quantum();assert witness['both_nil_squares_zero_and_ve_equals_i_ev_in_all6_original_coordinates'];assert witness['all256_actual_W_Gaussian_pair_swap_identities'];assert witness['Kbar_equals_minus_i_Ktranspose_exact'];h,u=sp.symbols('h u');K=ScalarField(h,u);hh,uu=K(h),K(u);n=hh+1+1/hh;t=uu+1/uu;T=t*t;L=n+1-T;M=(n-1)**2-T;H=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);base=hh*(hh*hh-1)*uu*(uu**4-1)*L*M*H;support=base.real*base.den*hh.real*uu.real;globalnorms=old['exact_global_projective_norm_ratio_ledgers']['three_global_pair_determinant_over_P2_norms'];coverpath='certificates/first_I_diagonal_remaining_all_pairings_in_actual_mixed_chart.json.gz';cover=archive(coverpath);first=archive('certificates/first_I_diagonal_remaining_finite_pairing_obstruction.json.gz');rawnorms={'1':first['two_actual_quartic_pairing_QQ_norms']['1'],'3':first['two_actual_quartic_pairing_QQ_norms']['3'],'4':cover['third_actual_quartic_QQ_pairing_norm']};checked={}
    for chart,ledger in globalnorms.items():
        extra=[]
        for text,e in ledger['irreducible_factor_powers']:
            p=fmpq_mpoly(text,K.context);g=p.gcd(support)
            if(p//g).total_degree()>0:extra.append((p,e))
        assert len(extra)==1 and extra[0][1]==2
        factor=next(x for x in rawnorms[chart]['factorizations']if x['name']=='norm_QQ_primitive_numerator')['factors'][0]['polynomial'];p=fmpq_mpoly(factor,K.context);lc=p.to_dict()[max(p.to_dict())];p=(1/lc)*p;assert p==extra[0][0];record=witness['three_global_homogeneous_charts'][chart];assert all(record[k]for k in['a_equals_formal_Gaussian_conjugate_x_exact','all_original_K_right_x_and_left_a_kernels_exact','all_original_L_parent_kernels_exact','secondary_Ka_equals_i_times_Gaussian_conjugate_L_exact','primitive_functional_and_scale_match_adopted_global_norms']);checked[chart]={'same_positive_global_pairing_factor':str(p),'exponent':2,'no_A46_or_E_F_nonunit_condition':True}
    assert cover['finite_residue_positive_rational_multiplication_minor']['rank']==312
    pins=['code/first_I_diagonal_remaining_quantum_parent_Koszul_witnesses.py',previous,'code/verify_first_I_diagonal_constructed_AS_finite_residue.py','research/proofs/FIRST_I_DIAGONAL_CONSTRUCTED_AS_FINITE_RESIDUE.tex',coverpath,'certificates/first_I_diagonal_remaining_finite_pairing_obstruction.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_L_zero_all_constructed_individual_Punit_AS.json.gz','certificates/first_I_diagonal_M_zero_all_constructed_individual_Punit_AS_and_uniform_Aut.json.gz','certificates/first_I_diagonal_H_zero_all_constructed_individual_Punit_AS.json.gz','certificates/first_I_diagonal_all_constructed_Pzero_target_exclusion.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex']
    out={'status':'ALL_ALLOWED_CLOSED_DIAGONAL_CONSTRUCTED_TARGET_AS_IFF_INDIVIDUAL_PUNIT_COMPLETE','base':'n!=-1,3,t(t2-4)!=0;all geometric points of constructedK12,both scalarNakayama signs','fresh_original_quantum_parent_and_cofactor_identities':witness,'whole_base_global_pairing_norm_support_audit':checked,'global_pairing_positive_cover_dependency':{'certificate':coverpath,'sha256':hashlib.sha256((ROOT/coverpath).read_bytes()).hexdigest(),'previous_global_ratio_certificate':previous},'new_nil_rank_proof':'B on E2 is alternating; L=vE1 and R=E1v are orthogonal. The quantum parent gives a nonzero common element ve=i ev. Nondegenerate Lplus has a nonzero first row, hence B|L is nonzero; cyclicity gives B|R nonzero. Each alternating restriction has rank>=2 and a nonzero radical from LintersectionR, so both spaces have dimension>=3; v2=0 bounds both by3. No chosen nil3 minor or A46 is inverted.','nonzero_parent_proof':'Lplus nondegenerate forces its raw2minor cofactor x nonzero,so K has rank>=2. If ev=0,cyclicity would give K=0. Thus ve=i ev is nonzero as required by the radical lemma.','four_plane_rank_proof':'Kbar=-i Ktranspose and a=barx give the primary left kernel. The opposite Gaussian pairing norm is a unit,so a!=0 and is independent of v since a1=0,v1=1. Thus rankK=2. The secondary quotient is identified by Frobenius with Ka=i barLplus,which has rank2 and the exact opposite parent kernel. u reciprocal supplies the other nil. The all-degreeFrobenius/two-perfect-pencil lemmas give Koszul AS4.','whole_constructed_iff_logic':'LMHunit is now complete with no finite residue;known L0/M0/H0 individualPunit theorems cover LMH0,h1 is complete,and every constructed Pzero point is targetexcluded. The faithfulflat u cover removes its auxiliary choice.','retained_full_group_results':'The full graded-isomorphism test using G(r),J now applies on the whole constructed targetAS locus;all AutGm and no nonidentityunipotents,including all special values.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes constructed diagonal AS iffindividualPunit;it does not assert original allclosed candidate exhaustion.','Diagonal source-exhaustion complement,other parameters/forms and completeAS4 remainOPEN.','The former finite17664 set has no remaining constructedAS sufficiency exception;its points were not classified by finite field sampling.']}
    assert time.monotonic()-start<600;signal.alarm(0);print('PASS all allowed closed diagonal constructed AS iff individualPunit','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'allclosed constructed diagonal Punit AS certificate mismatch'
