#!/usr/bin/env python3
"""Exact degree2 scalar-normal elements on the remaining sextic candidates.

Finite linear systems only,120s/field,2GiB,all matrices<1m entries.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def calculate(g,R,h):
    d=g.degree();theta=fmpq_poly([0,1]);Z=fmpq_poly([]);words=list(itertools.product(range(4),repeat=3));where={w:i for i,w in enumerate(words)};cubic=[]
    for r in R:
        for side in[0,1]:
            for a in range(4):
                row=[Z]*64
                for j,c in enumerate(r):
                    if c:w=(j//4,j%4);w=(a,)+w if side==0 else w+(a,);row[where[w]]=c
                cubic.append(row)
    def quotient(rows,words_count):
        A=fmpq_mat(len(rows)*d,words_count*d)
        for i,row in enumerate(rows):
            for j,c in enumerate(row):
                if c:
                    for k in range(d):
                        v=(c*theta**k)%g
                        for l in range(d):A[i*d+k,j*d+l]=v[l]
        E,rank=A.rref();piv=[next(j for j in range(A.ncols())if E[i,j])for i in range(rank)];free=[j for j in range(A.ncols())if j not in piv];B=fmpq_mat(A.ncols(),len(free))
        for i,j in enumerate(free):B[j,i]=1
        for i,j in enumerate(piv):
            for k,c in enumerate(free):B[j,k]=-E[i,c]
        assert A*B==fmpq_mat(A.nrows(),len(free));return B,free
    B2,free2=quotient(R,16);B3,free3=quotient(cubic,64);assert len(free2)==10*d and len(free3)==20*d;reports=[]
    for label,lam in [('1',fmpq_poly([1])),('-1',fmpq_poly([-1])),('i',h),('-i',-h)]:
        M=fmpq_mat(4*len(free3),len(free2))
        for j,index in enumerate(free2):
            pair=index//d;k=index%d;a,b=divmod(pair,4);left=theta**k;right=(lam*left)%g
            for x in range(4):
                u=where[(a,b,x)];v=where[(x,a,b)]
                for row in range(len(free3)):
                    M[x*len(free3)+row,j]=sum((left[l]*B3[u*d+l,row]-right[l]*B3[v*d+l,row]for l in range(d)),fmpq(0))
        E,rank=M.rref();assert rank%d==0;kernel_dimension=len(free2)-rank;reports.append({'lambda':label,'scalar_normal_quadratic_dimension_over_field':kernel_dimension//d,'QQ_equation_rank':rank})
    return reports


def run():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_quadratic_normal';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());pc=fmpq_mpoly_ctx.get(('x',));records=[]
    for number,field in enumerate(parent['records'][2:],2):
        signal.alarm(120);g=fmpq_poly([fmpq(c)for c in field['field_polynomial']]);d=g.degree()
        def parse(text):
            D=fmpq_mpoly(text,pc).to_dict();return fmpq_poly([D.get((k,),0)for k in range(d)])
        R=[[parse(c)for c in row]for row in field['relations']];result=calculate(g,R,parse(field['i_polynomial']));records.append({'field':number,'tests':result});print('QUADRATIC_NORMAL',number,result,'seconds',time.monotonic()-begin,flush=True)
    report={'status':'EXACT_SCALAR_NORMAL_QUADRATIC_SEARCH_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['This tests only scalar normalizing automorphisms,not every normal element.','No AS sufficiency inferred.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
