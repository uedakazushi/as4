#!/usr/bin/env python3
"""Small exact graded quotients through degree7 after the proved P-linear flag.

After degree4,the original ideal has no new generators. Use
R[d-2] tensor wedge2(V) -> R[d-1] tensor V -> R[d] ->0.
Border<=500,raw relation entries<=1m,120s/stage,2GiB,600s whole.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq_mat,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_graded_quotient';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_iterated_linear_saturation/report.json').read_text());record=parent['stages'][1];ctx=fmpq_mpoly_ctx.get(tuple(record['names']));n=len(ctx.names());assert n==9
    Q=[fmpq_mpoly(q,ctx)for q in record['Q']];Pf=[fmpq_mpoly(q,ctx)for q in record['Pf']];P=fmpq_mpoly(record['P'],ctx);zero=fmpq(0);one=fmpq(1);basis={};NF={};where={};border={};stages=[]
    def mons(d):return [tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),d)]
    def enc(M):return [[str(M[i,j])for j in range(M.ncols())]for i in range(M.nrows())]
    def normalform(M,labels,d,label):
        assert M.ncols()<=715 and M.nrows()*M.ncols()<=1000000
        R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];free=[j for j in range(M.ncols())if j not in piv];B=fmpq_mat(M.ncols(),len(free))
        for j,c in enumerate(free):B[c,j]=1
        for i,p in enumerate(piv):
            for j,c in enumerate(free):B[p,j]=-R[i,c]
        assert M*B==fmpq_mat(M.nrows(),len(free))
        base=[labels[j]for j in free];assert len(set(base))==len(base)
        entry={'degree':d,'kind':label,'source_rows':M.nrows(),'coefficient_columns':M.ncols(),'rank':rank,'dimension':len(free),'basis_monomials':[list(m)for m in base],'projection':enc(B)};stages.append(entry);(work/('degree'+str(d)+'.json')).write_text(json.dumps(entry,indent=2)+'\n');print('EXACT_GRADED_QUOTIENT',d,'dimension',len(free),'rank',rank,'seconds',time.monotonic()-begin,flush=True)
        return B,base
    for d in[2,3,4]:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));labels=mons(d);where[d]={m:j for j,m in enumerate(labels)}
        if d==2:S=Q
        elif d==3:S=[q*ctx.gen(i)for q in Q for i in range(n)]
        else:S=[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf
        dictionaries=[q.to_dict()for q in S];M=fmpq_mat([[q.get(m,0)for m in labels]for q in dictionaries]);NF[d],basis[d]=normalform(M,labels,d,'original homogeneous sources')
    @lru_cache(None)
    def nf(d,m):
        if d<=4:return tuple(NF[d][where[d][m],j]for j in range(NF[d].ncols()))
        i=next(i for i,e in enumerate(m)if e);a=list(m);a[i]-=1;previous=nf(d-1,tuple(a));B=border[d];result=[fmpq(0)]*B.ncols()
        for h,c in enumerate(previous):
            if c:
                for j in range(B.ncols()):
                    if B[h*n+i,j]:result[j]+=c*B[h*n+i,j]
        return tuple(result)
    for d in[5,6,7]:
        assert time.monotonic()-begin<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));prev=len(basis[d-1]);width=prev*n;assert width<=500,'500-border finite gate'
        labels=[tuple(m[j]+int(j==i)for j in range(n))for m in basis[d-1]for i in range(n)];raw=[]
        for b in basis[d-2]:
            products=[nf(d-1,tuple(b[j]+int(j==i)for j in range(n)))for i in range(n)]
            for i,j in itertools.combinations(range(n),2):
                row=[fmpq(0)]*width
                for h in range(prev):row[h*n+j]+=products[i][h];row[h*n+i]-=products[j][h]
                raw.append(row)
        assert len(raw)*width<=1000000 and len(raw)<=2000,'commutative border storage gate'
        M=fmpq_mat(raw);border[d],basis[d]=normalform(M,labels,d,'all lower-degree commutations;no new generators')
        for h,m in enumerate(basis[d]):assert nf(d,m)==tuple(fmpq(int(j==h))for j in range(len(basis[d])))
    def evaluate(poly,d):
        total=[fmpq(0)]*len(basis[d])
        for m,c in poly.to_dict().items():
            assert sum(m)==d;v=nf(d,tuple(map(int,m)))
            for j,a in enumerate(v):total[j]+=c*a
        return total
    signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));square=P*P;psq=evaluate(square,6);targets=[evaluate(square*ctx.gen(i),7)for i in range(n)];E=fmpq_mat([[targets[j][i]for j in range(n)]for i in range(len(basis[7]))]);R,rank=E.rref();piv=[next(j for j in range(n)if R[i,j])for i in range(rank)];free=[j for j in range(n)if j not in piv];linears=[]
    for j in free:
        v=[fmpq(0)]*n;v[j]=1
        for i,p in enumerate(piv):v[p]=-R[i,j]
        assert E*fmpq_mat([[c]for c in v])==fmpq_mat(E.nrows(),1);linears.append({'linear':str(sum((c*ctx.gen(i)for i,c in enumerate(v)),ctx.constant(0))),'vector':list(map(str,v))})
    report={'status':'EXACT_GRADED_QUOTIENT_DISCOVERY_ORIGINAL_IDEAL_THROUGH_DEGREE7','names':ctx.names(),'original_Q':list(map(str,Q)),'original_Pf':list(map(str,Pf)),'P':str(P),'stages':stages,'P_square_class_degree6':list(map(str,psq)),'P_square_is_zero':not any(psq),'P_square_linear_targets_degree7':[[str(c)for c in q]for q in targets],'P_square_linear_colon':linears,'seconds':time.monotonic()-begin,'limits':['The exact lower-degree commutative presentation lemma must accompany independent original-source replay.','No AS sufficiency or wholeAS4 classification is inferred.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'P2zero',report['P_square_is_zero'],'P2linears',[q['linear']for q in linears],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
