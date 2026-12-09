#!/usr/bin/env python3
"""Strict variable drops by exact small graded coefficient quotients.

Original ideal generated in degrees2/4. Degree<=7,border<=500,
raw relations<=1665,entries<=1m,120s/stage,600s whole,2GiB.
No old stopped membership or Groebner calculation is restarted.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_simple_tau2_graded_P2_linear import monomials


def calculate(ctx,Q,Pf,P,work,begin,last_degree=7):
    n=len(ctx.names());basis={};NF={};where={};border={};stages=[]
    def enc(M):return [[str(M[i,j])for j in range(M.ncols())]for i in range(M.nrows())]
    def normalform(M,labels,d,label):
        assert M.ncols()<=715 and M.nrows()*M.ncols()<=1000000 and M.nrows()<=1665
        R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];free=[j for j in range(M.ncols())if j not in piv];B=fmpq_mat(M.ncols(),len(free))
        for j,c in enumerate(free):B[c,j]=1
        for i,p in enumerate(piv):
            for j,c in enumerate(free):B[p,j]=-R[i,c]
        assert M*B==fmpq_mat(M.nrows(),len(free));base=[labels[j]for j in free];assert len(set(base))==len(base)
        entry={'degree':d,'kind':label,'source_rows':M.nrows(),'coefficient_columns':M.ncols(),'rank':rank,'dimension':len(free),'basis_monomials':[list(m)for m in base],'projection':enc(B)};stages.append(entry)
        (work/('degree'+str(d)+'.json')).write_text(json.dumps(entry,indent=2)+'\n');print('EXACT_NEW_QUOTIENT',n,d,'dim',len(free),'rank',rank,'seconds',time.monotonic()-begin,flush=True)
        return B,base
    for d in[2,3,4]:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));labels=monomials(n,d);where[d]={m:j for j,m in enumerate(labels)}
        if d==2:S=Q
        elif d==3:S=[q*ctx.gen(i)for q in Q for i in range(n)]
        else:S=[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf
        dictionaries=[q.to_dict()for q in S];M=fmpq_mat([[q.get(m,0)for m in labels]for q in dictionaries]);NF[d],basis[d]=normalform(M,labels,d,'original homogeneous sources')
        if not basis[d]:return {'stages':stages,'Punit_excluded_by_zero_quotient_degree':d}
    @lru_cache(None)
    def nf(d,m):
        if d<=4:return tuple(NF[d][where[d][m],j]for j in range(NF[d].ncols()))
        i=next(i for i,e in enumerate(m)if e);a=list(m);a[i]-=1;previous=nf(d-1,tuple(a));B=border[d]
        return tuple(sum((c*B[h*n+i,j]for h,c in enumerate(previous)if c),fmpq(0))for j in range(B.ncols()))
    assert last_degree in [7,8]
    for d in range(5,last_degree+1):
        assert time.monotonic()-begin<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));prev=len(basis[d-1]);width=prev*n;assert width<=500
        labels=[tuple(m[j]+int(j==i)for j in range(n))for m in basis[d-1]for i in range(n)];raw=[]
        for b in basis[d-2]:
            products=[nf(d-1,tuple(b[j]+int(j==i)for j in range(n)))for i in range(n)]
            for i,j in itertools.combinations(range(n),2):
                row=[fmpq(0)]*width
                for h in range(prev):row[h*n+j]+=products[i][h];row[h*n+i]-=products[j][h]
                raw.append(row)
        assert len(raw)<=1665 and len(raw)*width<=1000000
        M=fmpq_mat(raw);border[d],basis[d]=normalform(M,labels,d,'all lower-degree commutations;no new generators')
        for h,m in enumerate(basis[d]):assert nf(d,m)==tuple(fmpq(int(j==h))for j in range(len(basis[d])))
        if not basis[d]:return {'stages':stages,'Punit_excluded_by_zero_quotient_degree':d}
    def evaluate(poly,d):
        total=[fmpq(0)]*len(basis[d])
        for m,c in poly.to_dict().items():
            assert sum(m)==d
            for j,a in enumerate(nf(d,tuple(map(int,m)))):total[j]+=c*a
        return total
    square=P*P;psq=evaluate(square,6);targets=[evaluate(square*ctx.gen(i),7)for i in range(n)]
    E=fmpq_mat([[targets[j][i]for j in range(n)]for i in range(len(basis[7]))]);R,rank=E.rref();piv=[next(j for j in range(n)if R[i,j])for i in range(rank)];free=[j for j in range(n)if j not in piv];linears=[]
    for j in free:
        v=[fmpq(0)]*n;v[j]=1
        for i,p in enumerate(piv):v[p]=-R[i,j]
        assert E*fmpq_mat([[c]for c in v])==fmpq_mat(E.nrows(),1)
        linears.append({'linear':str(sum((c*ctx.gen(i)for i,c in enumerate(v)),ctx.constant(0))),'vector':list(map(str,v))})
    return {'stages':stages,'P_square_class_degree6':list(map(str,psq)),'P_square_is_zero':not any(psq),'P_square_linear_targets_degree7':[[str(c)for c in q]for q in targets],'P_square_linear_colon':linears}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_iterated_P2_graded';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=archive('research_inputs/first_I_simple_tau2_graded_quotient_discovery.json.gz');ctx=fmpq_mpoly_ctx.get(tuple(parent['names']))
    Q=[fmpq_mpoly(q,ctx)for q in parent['original_Q']];Pf=[fmpq_mpoly(q,ctx)for q in parent['original_Pf']];P=fmpq_mpoly(parent['P'],ctx)
    current=parent;records=[];images=list(ctx.gens());status=None
    for step in range(9):
        assert time.monotonic()-begin<600
        if current.get('P_square_is_zero')or current.get('Punit_excluded_by_zero_quotient_degree'):
            status='ALL_PUNIT_CANDIDATES_EXCLUDED_BY_EXACT_GRADED_QUOTIENT';break
        flags=current['P_square_linear_colon'];n=len(ctx.names())
        if not flags:status='P_SQUARED_LINEAR_SATURATION_STABLE';break
        vectors=[[fmpq(c)for c in q['vector']]for q in flags];R,rank=fmpq_mat(vectors).rref();assert rank==len(flags)
        piv=[next(j for j in range(n)if R[i,j])for i in range(rank)];free=[j for j in range(n)if j not in piv]
        if not free:status='ALL_PUNIT_CANDIDATES_EXCLUDED_BY_FULL_LINEAR_FLAGS';break
        new=fmpq_mpoly_ctx.get(tuple('w'+str(j)for j in range(len(free))));W=new.gens();local=[new.constant(0)]*n
        for j,w in zip(free,W):local[j]=w
        for i,p in enumerate(piv):local[p]=-sum((R[i,j]*local[j]for j in free),new.constant(0))
        assert all(not sum((v[j]*local[j]for j in range(n)),new.constant(0))for v in vectors)
        images=[q.compose(*local)for q in images];Q=[q.compose(*local)for q in Q];Pf=[q.compose(*local)for q in Pf];P=P.compose(*local);ctx=new
        item={'step':step,'names':ctx.names(),'parent_kernel_images':list(map(str,local)),'nine_coordinate_images':list(map(str,images)),'original_Q':list(map(str,Q)),'original_Pf':list(map(str,Pf)),'P':str(P)}
        if not P:item['P_polynomial_zero']=True;records.append(item);status='ALL_PUNIT_CANDIDATES_EXCLUDED_BY_ZERO_P';break
        here=work/('stage'+str(step));here.mkdir(exist_ok=True);current=calculate(ctx,Q,Pf,P,here,begin);item.update(current);records.append(item)
        (here/'report.json').write_text(json.dumps(item,indent=2)+'\n');print('NEW_P2_FLAGS',len(ctx.names()),[q['linear']for q in current.get('P_square_linear_colon',[])],flush=True)
    assert status is not None
    report={'status':status,'stages':records,'seconds':time.monotonic()-begin,'limits':['Independent fresh original-source replay is required before adoption.','AS sufficiency and fullAS4 are not inferred.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(status,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
