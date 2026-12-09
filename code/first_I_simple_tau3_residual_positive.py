#!/usr/bin/env python3
"""All-three-target QQ residual on the new fixed tau3 input.

300-square core,at most1m entries,120s/2GiB. No adaptive RF solve.
Original positive weights require reversal of the completed828 prefix.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_tau2_residual_lift import read_constant


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_residual';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();old=ROOT/'work/first_I_simple_tau3_prefix';parent=json.loads((old/'report.json').read_text());assert parent['status']=='NEW_TAU3_ORIGINAL_COMPLETED828_PREFIX'
    ns,nt,cols=read_constant(old/'prescribed828_state.bin');assert(ns,nt)==(837,3);keys=sorted(k for k in cols if k<1665);rows=sorted({r for col in cols.values()for r in col});assert len(keys)==837 and len(rows)*837<=1000000
    data=[[cols[k].get(r,0)for k in keys]for r in rows];M=fmpq_mat(data);rank=M.rank();assert 0<rank<=300
    picked=None
    for p in[1009,1013,1019,1021,1031,1033,1039,1049]:
        A=nmod_mat([[c%p for c in row]for row in data],p);E,rr=A.rref()
        if rr!=rank:continue
        chosen=[next(j for j in range(837)if E[i,j])for i in range(rank)];B=nmod_mat([[data[i][j]%p for j in chosen]for i in range(len(rows))],p);ER,rr=B.transpose().rref();assert rr==rank;selectedrows=[next(j for j in range(len(rows))if ER[i,j])for i in range(rank)];picked=(p,chosen,selectedrows);break
    assert picked is not None;p,chosen,selectedrows=picked;sourcekeys=[keys[j]for j in chosen];pivrows=[rows[j]for j in selectedrows];A=fmpq_mat([[cols[k].get(r,0)for k in sourcekeys]for r in pivrows]);B=fmpq_mat([[cols[k].get(r,0)for k in[1665,1666,1667]]for r in pivrows]);X=A.solve(B)
    large=fmpq_mat([[cols[k].get(r,0)for k in sourcekeys]for r in rows]);rhs=fmpq_mat([[cols[k].get(r,0)for k in[1665,1666,1667]]for r in rows]);assert large*X==rhs,'one or more actual PL targets are outside the residual span'
    bad=fmpq_mat(X);bad[0,0]+=1;assert large*bad!=rhs
    with(work/'weights.txt').open('w')as out:
        out.write(str(rank)+'\n')
        for i,key in enumerate(sourcekeys):out.write(str(key)+' '+' '.join(str(X[i,j])for j in range(3))+'\n')
    result={'status':'NEW_TAU3_ALL_THREE_PL_RESIDUAL_POSITIVE_IDENTITIES','original_residual_rows':len(rows),'source_count':837,'exact_QQ_rank':rank,'selected_source_keys':sourcekeys,'selected_rows':pivrows,'positive_weights':[[str(X[i,j])for j in range(3)]for i in range(rank)],'all_actual_residual_rows_exact':True,'actual_changed_weight_rejected':True,'seconds':time.monotonic()-begin,'limits':['Full original1665-source positive weights must be obtained by prefix reversal and independently replayed.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'rank',rank,'rows',len(rows),'seconds',result['seconds'],flush=True);return result


if __name__=='__main__':run()
