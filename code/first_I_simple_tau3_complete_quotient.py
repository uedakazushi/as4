#!/usr/bin/env python3
"""A complete residual QQ quotient,not the stopped300-square solver.

Same adopted715 coefficient columns/1m entries,120s/2GiB as graded replay.
Include every537 remaining original monomial rows,including zero rows.
"""
import hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_tau2_residual_lift import read_constant


def calculate(state):
    ns,nt,C=read_constant(state);assert(ns,nt)==(837,3);keys=sorted(k for k in C if k<1665)
    prescription=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt';seq=[tuple(map(int,line.split()))for line in prescription.read_text().splitlines()[1:]];assert len(seq)==828;pivrows={r for k,r in seq};assert len(pivrows)==828
    allrows=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];rows=sorted(set(allrows)-pivrows);assert len(rows)==537 and all(r in rows for col in C.values()for r in col)
    M=fmpq_mat([[C[k].get(r,0)for r in rows]for k in keys]);assert M.ncols()<=715 and M.nrows()*M.ncols()<=1000000;E,rank=M.rref();assert rank==304
    piv=[next(j for j in range(len(rows))if E[i,j])for i in range(rank)];free=[j for j in range(len(rows))if j not in piv];B=fmpq_mat(len(rows),len(free))
    for j,c in enumerate(free):B[c,j]=1
    for i,p in enumerate(piv):
        for j,c in enumerate(free):B[p,j]=-E[i,c]
    assert M*B==fmpq_mat(837,len(free))and B.rank()==len(free)==233
    T=fmpq_mat([[C[k].get(r,0)for r in rows]for k in[1665,1666,1667]]);assert T*B==fmpq_mat(3,len(free))
    wrong=fmpq_mat(T);wrong[0,free[0]]+=1;assert wrong*B!=fmpq_mat(3,len(free))
    return {'status':'TAU3_ALL_THREE_ORIGINAL_PL_CLASSES_ZERO_IN_COMPLETE_QUOTIENT','all_remaining_monomial_rows':rows,'all_residual_sources':837,'exact_residual_rank_QQ':rank,'complete_original_degree4_source_rank':828+rank,'complete_original_degree4_quotient_dimension':len(free),'all_three_actual_target_classes_zero':True,'all_source_projection_products_zero':True,'projection_full_rank':len(free),'actual_target_coefficient_change_rejected':True}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_complete_quotient';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();state=ROOT/'work/first_I_simple_tau3_residual/independent_state.bin';report=calculate(state);report['independent_state_sha256']=hashlib.sha256(state.read_bytes()).hexdigest();report['seconds']=time.monotonic()-begin;signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rank',report['complete_original_degree4_source_rank'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
