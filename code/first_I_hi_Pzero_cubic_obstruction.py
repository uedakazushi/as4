#!/usr/bin/env python3
"""Original cubic quotient at the hi Pfaffian boundary by QQ restriction.

120s/2GiB;one exact192x256 rational matrix,49152 entries.
The rank is computed from every original left/right multiple of the full
six-dimensional relation space.No known-family identification is assumed.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT
from first_I_hi_Pzero_actual_tensor import compute as actual


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=actual();signal.alarm(max(1,int(120-(time.monotonic()-start))));raw=r['actual_full_flattening_relation_basis']
    def scalar(c):
        assert len(c['real'])<=1 and len(c['imag'])<=1 and len(c['den'])==1
        den=fmpq(c['den'][0]);return[fmpq((c[k]or['0'])[0])/den for k in['real','imag']]
    coefficients=[[scalar(c[0])+scalar(c[1])for c in row]for row in raw];zero=[fmpq(0)]*4
    rows=[];labels=[]
    for side in['left','right']:
        for generator in range(4):
            for index,row in enumerate(coefficients):
                data=[zero for _ in range(64)]
                for(a,b),c in zip(itertools.product(range(4),repeat=2),row):
                    w=(generator,a,b)if side=='left'else(a,b,generator);data[16*w[0]+4*w[1]+w[2]]=c
                for k in range(4):
                    out=[]
                    for a,b,c,d in data:out.extend(([a,b,c,d],[-b,a,-d,c],[-7*c,-7*d,a,b],[7*d,-7*c,-b,a])[k])
                    rows.append(out);labels.append([side,generator,index,k])
    M=fmpq_mat(rows);assert M.nrows()==192 and M.ncols()==256 and M.nrows()*M.ncols()==49152
    rr,rank=M.rref();assert rank%4==0;grank=rank//4;dimension=64-grank
    assert M.rank()==rank
    print('HI_PZERO_ORIGINAL_CUBIC_FULL_QQ_RANK',rank,'field_rank',grank,'A3_dimension',dimension,flush=True)
    report={'status':'HI_PZERO_ORIGINAL_CUBIC_QUOTIENT_EXACT','actual_tensor_and_full_relation_source':r,'restriction_field_basis':['1','i','g','i*g'],'field_equations':['i^2=-1','g^2=-7'],'all_original_cubic_source_labels':labels,'rational_matrix_shape':[192,256],'all_exact_rational_entries':[[str(c)for c in row]for row in rows],'exact_QQ_rank':rank,'exact_number_field_rank':grank,'actual_A3_dimension':dimension,'target_A3_dimension':20,'NONAS_cubic_obstruction':dimension!=20,'limits':['No conclusion is inferred from low-degree agreement;ifA3 differs it is a necessary-condition obstruction.','AllPzero points are covered only after connecting uniqueness and conjugation to the projective boundary theorem.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();out=ROOT/'work/first_I_hi_Pzero_cubic_obstruction.json';assert not out.exists();out.write_text(json.dumps(r,indent=2)+'\n')
