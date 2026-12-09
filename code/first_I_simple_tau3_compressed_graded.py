#!/usr/bin/env python3
"""Complete graded quotient with exact zero/proportional row compression.

The previous full-row-storage method stopped at1692>1665 degree5 rows.
Here every original commutation is streamed and matched componentwise to
zero or a rational multiple of a retained row. Stored rows<=1665,border500,
entries1m,degree8,120s/stage,600s whole,2GiB;no old limit is increased.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau3_closed_source import generate


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_compressed_graded';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();ctx,Q,Pf,P,meta=generate();n=9;basis={};projection={};indices={};stages=[]
    def normalform(M,labels,d,counts):
        assert M.ncols()<=715 and M.nrows()<=1665 and M.nrows()*M.ncols()<=1000000
        R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];free=[j for j in range(M.ncols())if j not in piv];B=fmpq_mat(M.ncols(),len(free))
        for j,c in enumerate(free):B[c,j]=1
        for i,p in enumerate(piv):
            for j,c in enumerate(free):B[p,j]=-R[i,c]
        assert M*B==fmpq_mat(M.nrows(),len(free));base=[labels[j]for j in free];assert len(set(base))==len(base)
        record={'degree':d,'source_rows':M.nrows(),'coefficient_columns':M.ncols(),'rank':rank,'dimension':len(free),'basis_monomials':[list(m)for m in base],'projection':[[str(B[i,j])for j in range(B.ncols())]for i in range(B.nrows())],**counts};stages.append(record);(work/('degree'+str(d)+'.json')).write_text(json.dumps(record,indent=2)+'\n');print('COMPRESSED_EXACT_QUOTIENT',d,'dim',len(free),'rank',rank,counts,'seconds',time.monotonic()-begin,flush=True);return B,base
    for d in[2,3,4]:
        labels=[tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),d)];indices[d]={m:i for i,m in enumerate(labels)}
        S=Q if d==2 else([q*ctx.gen(i)for q in Q for i in range(n)]if d==3 else[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf);D=[q.to_dict()for q in S];M=fmpq_mat([[q.get(m,0)for m in labels]for q in D]);projection[d],basis[d]=normalform(M,labels,d,{'source_kind':'all original homogeneous generators'})
    @lru_cache(None)
    def nf(d,m):
        if d<=4:return tuple(projection[d][indices[d][m],j]for j in range(len(basis[d])))
        i=next(i for i,c in enumerate(m)if c);a=list(m);a[i]-=1;prev=nf(d-1,tuple(a));B=projection[d]
        return tuple(sum((c*B[h*n+i,j]for h,c in enumerate(prev)if c),fmpq(0))for j in range(B.ncols()))
    for d in[5,6,7,8]:
        assert time.monotonic()-begin<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-begin)))));width=len(basis[d-1])*n;assert width<=500;labels=[tuple(m[j]+int(i==j)for j in range(n))for m in basis[d-1]for i in range(n)];kept={};rows=[];raw=0;zero=0;duplicate=0
        for m in basis[d-2]:
            products=[nf(d-1,tuple(m[j]+int(i==j)for j in range(n)))for i in range(n)]
            for a,b in itertools.combinations(range(n),2):
                raw+=1;row={}
                for h in range(len(basis[d-1])):
                    for j,c in[(h*n+b,products[a][h]),(h*n+a,-products[b][h])]:
                        if c:row[j]=row.get(j,fmpq(0))+c
                row={j:c for j,c in row.items()if c}
                if not row:zero+=1;continue
                leading=row[min(row)];normalized=tuple((j,row[j]/leading)for j in sorted(row))
                assert all(row[j]==leading*c for j,c in normalized)
                if normalized in kept:duplicate+=1;continue
                kept[normalized]=len(rows);rows.append(dict(normalized));assert len(rows)<=1665 and len(rows)*width<=1000000
        assert raw==len(basis[d-2])*36 and zero+duplicate+len(rows)==raw
        M=fmpq_mat([[row.get(j,0)for j in range(width)]for row in rows]);projection[d],basis[d]=normalform(M,labels,d,{'source_kind':'complete lower-degree commutations,exact zero/proportional compression','all_original_candidate_relations':raw,'zero_rows':zero,'proportional_duplicate_rows':duplicate,'all_actual_rational_rescalings_exact':True})
        assert all(nf(d,m)==tuple(projection[d][i,j]for j in range(len(basis[d])))for i,m in enumerate(labels))
    def evaluate(poly,d):
        result=[fmpq(0)]*len(basis[d])
        for m,c in poly.to_dict().items():
            assert sum(m)==d
            for j,a in enumerate(nf(d,tuple(map(int,m)))):result[j]+=c*a
        return result
    square=P*P;psq=evaluate(square,6);targets=[evaluate(square*ctx.gen(j),7)for j in range(n)];T=fmpq_mat([[targets[j][i]for j in range(n)]for i in range(len(basis[7]))]);E,rank=T.rref();piv=[next(j for j in range(n)if E[i,j])for i in range(rank)];free=[j for j in range(n)if j not in piv];flags=[]
    for j in free:
        v=[fmpq(0)]*n;v[j]=1
        for i,p in enumerate(piv):v[p]=-E[i,j]
        assert T*fmpq_mat([[c]for c in v])==fmpq_mat(T.nrows(),1);flags.append({'linear':str(sum((c*ctx.gen(i)for i,c in enumerate(v)),ctx.constant(0))),'vector':list(map(str,v))})
    report={'status':'NEW_TAU3_COMPRESSED_EXACT_GRADED_QUOTIENT_DISCOVERY','names':ctx.names(),'original_Q':list(map(str,Q)),'original_Pf':list(map(str,Pf)),'P':str(P),'metadata':meta,'stages':stages,'P_square_is_zero':not any(psq),'P_square_class_degree6':list(map(str,psq)),'P_square_linear_colon':flags,'seconds':time.monotonic()-begin,'limits':['Independent all-original-commutation replay still required before adoption.','No AS sufficiency inferred from coefficient quotient dimensions.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'flags',flags,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
