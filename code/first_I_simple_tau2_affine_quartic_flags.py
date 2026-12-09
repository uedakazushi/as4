#!/usr/bin/env python3
"""Exact positive affine flags from the entire degree4 source on v11=1.

Different constant-QQ method;no symbolic/CAS solver is restarted.715 monomial
rows,1320 source columns,selected636 independent columns;120s and2GiB.
"""
import itertools,json,resource,signal,time
from flint import nmod_mat,fmpq_mat,fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_two_linear_source import generate


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_affine_quartic_flags';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    cols,metadata=generate(work);mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)]
    M=nmod_mat([[cols[j].get(r,0)%1009 for j in range(1320)]for r in range(715)],1009);N,rank=M.rref();assert rank==636
    selected=[next(j for j in range(1320)if N[i,j])for i in range(rank)];assert len(set(selected))==rank
    # Highest affine degrees first;the final ten columns are1,u0,...,u8.
    order=sorted(range(715),key=lambda r:(4-mons[r][9],mons[r][:9]),reverse=True);high=[r for r in order if 4-mons[r][9]>=2];low=[r for r in order if 4-mons[r][9]<=1];assert(len(high),len(low))==(705,10)
    order=high+low;A=[[cols[j].get(r,0)for r in order]for j in selected]
    matrix=fmpq_mat([row+[int(i==j)for j in range(rank)]for i,row in enumerate(A)]);R,rr=matrix.rref();assert rr==rank
    ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)));records=[]
    for i in range(rank):
        if any(R[i,j]for j in range(705)):continue
        assert any(R[i,j]for j in range(705,715)),'selected rows must remain independent before augmentation'
        coefficients=[R[i,715+h]for h in range(rank)];total=[fmpq(0)for r in range(715)]
        for key,c in zip(selected,coefficients):
            if c:
                for r,a in cols[key].items():total[r]+=c*a
        assert all(total[order[j]]==R[i,j]for j in range(715))
        linear=ctx.from_dict({mons[order[j]][:9]:R[i,j]for j in range(705,715)if R[i,j]})
        records.append({'linear':str(linear),'selected_source_weights':[str(c)for c in coefficients],'all715_original_coefficients_exact':True})
    report={'status':'EXACT_AFFINE_LINEAR_FLAGS_FROM_ORIGINAL_QUARTIC_SPACE'if records else'EXACT_NO_AFFINE_LINEAR_FLAGS_IN_ORIGINAL_QUARTIC_SPACE',
            'selected_source_keys':selected,'rank_lower':rank,'affine_high_monomial_count':705,'linear_low_monomial_count':10,'records':records,
            'source_input_sha256':metadata['input_sha256'],'seconds':time.monotonic()-start,
            'limits':['Only the selected constant degree4 source span and v11=1 are used.','AS sufficiency,candidate count and higher-degree consequences remain separate.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'flags',len(records),'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
