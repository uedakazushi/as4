#!/usr/bin/env python3
"""Finite-field discovery only,exact quadratic quotients through degree8.

Border<=500,source rows<=1665,1000000 entries,degree8,120s,2GiB.
No characteristic-zero or AS sufficiency conclusion from these samples.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT


def calculate(R,p):
    n=4;basis={1:[(i,)for i in range(4)]};NF={};stages=[];where={w:i for i,w in enumerate(itertools.product(range(4),repeat=2))}
    def quotient(M,labels,d):
        A,rank=M.rref();piv=[next(j for j in range(M.ncols())if A[i,j])for i in range(rank)];free=[j for j in range(M.ncols())if j not in piv];B=nmod_mat(M.ncols(),len(free),p)
        for j,c in enumerate(free):B[c,j]=1
        for i,c in enumerate(piv):
            for j,k in enumerate(free):B[c,j]=-int(A[i,k])%p
        assert M*B==nmod_mat(M.nrows(),len(free),p);NF[d]=B;basis[d]=[labels[j]for j in free];stages.append({'degree':d,'dimension':len(free),'rank':rank,'all_quadratic_sources':M.nrows(),'border':M.ncols()})
    quotient(nmod_mat(R,p),list(where),2)
    @lru_cache(None)
    def nf(d,w):
        if d==1:return tuple(int(w[0]==i)for i in range(4))
        if d==2:return tuple(int(NF[2][where[w],j])for j in range(len(basis[2])))
        prev=nf(d-1,w[:-1]);B=NF[d]
        return tuple(sum(c*int(B[4*h+w[-1],j])for h,c in enumerate(prev)if c)%p for j in range(B.ncols()))
    for d in range(3,9):
        width=4*len(basis[d-1]);assert width<=500;labels=[w+(i,)for w in basis[d-1]for i in range(4)];rows=[]
        for w in basis[d-2]:
            products=[nf(d-1,w+(i,))for i in range(4)]
            for r in R:
                row=[0]*width
                for a,b in itertools.product(range(4),repeat=2):
                    c=r[4*a+b]
                    if c:
                        for j,v in enumerate(products[a]):row[4*j+b]=(row[4*j+b]+c*v)%p
                rows.append(row)
        assert len(rows)<=1665 and len(rows)*width<=1000000
        quotient(nmod_mat(rows,p),labels,d)
    return stages


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_modular_higher';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());pc=fmpq_mpoly_ctx.get(('x',));records=[]
    for field_index,field in enumerate(parent['records'][2:],2):
        coeff=[fmpq(c)for c in field['field_polynomial']];d=len(coeff)-1;relations=[]
        for row in field['relations']:relations.append([fmpq_mpoly(c,pc).to_dict()for c in row])
        for p in[1009,1013,1021,1033]:
            def scalar(q):return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
            if any(int(q.denominator)%p==0 for q in coeff)or any(int(q.denominator)%p==0 for row in relations for D in row for q in D.values()):continue
            g=[scalar(q)for q in coeff];roots=[k for k in range(p)if sum(c*pow(k,j,p)for j,c in enumerate(g))%p==0]
            for root in roots:
                R=[[sum(scalar(c)*pow(root,int(m[0]),p)for m,c in D.items())%p for D in row]for row in relations];stages=calculate(R,p);record={'field_record':field_index,'prime':p,'theta_root':root,'quotients':stages};records.append(record);print('MODULAR_ONLY',field_index,p,root,[q['dimension']for q in stages],'seconds',time.monotonic()-begin,flush=True)
    report={'status':'FINITE_FIELD_HIGHER_QUOTIENT_DISCOVERY_ONLY','records':records,'seconds':time.monotonic()-begin,'limits':['Finite-field dimensions do not prove characteristic-zero Hilbert dimensions or AS sufficiency.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
