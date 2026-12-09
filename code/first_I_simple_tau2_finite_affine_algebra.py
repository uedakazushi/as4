#!/usr/bin/env python3
"""Exact finite algebra of the completed small coefficient basis; discovery."""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def calculate(names,basis):
    ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='degrevlex');zero=ctx.constant(0);G=[fmpq_mpoly(q,ctx)for q in basis];G=[g/g.leading_coefficient()for g in G];leads=[next(g.terms())[0]for g in G];n=len(names)
    def nf(p):
        out=zero;steps=0
        while p:
            steps+=1;assert steps<=100000 and len(p)<=100000
            m,c=next(p.terms());j=next((j for j,l in enumerate(leads)if all(a>=b for a,b in zip(m,l))),None)
            if j is None:term=ctx.from_dict({m:c});out+=term;p-=term
            else:p-=ctx.from_dict({tuple(a-b for a,b in zip(m,leads[j])):c})*G[j]
        return out
    def standard(m):return not any(all(a>=b for a,b in zip(m,l))for l in leads)
    free=[i for i in range(n)if standard(tuple(int(j==i)for j in range(n)))];mons=[(0,)*n]+[tuple(int(j==i)for j in range(n))for i in free]
    assert all(not standard(tuple(int(k==i)+int(k==j)for k in range(n)))for i in range(n)for j in range(i,n))
    d=len(mons);where={m:i for i,m in enumerate(mons)};M=[]
    for i in range(n):
        A=fmpq_mat(d,d)
        for j,m in enumerate(mons):
            v=nf(ctx.from_dict({tuple(a+int(k==i)for k,a in enumerate(m)):1}))
            for mon,c in v.to_dict().items():assert mon in where;A[where[mon],j]=c
        M.append(A)
    assert all(A*B==B*A for A,B in itertools.combinations(M,2))
    polys=[]
    for i,A in enumerate(M):
        p=A.charpoly();content,factors=p.factor();polys.append({'variable':names[i],'charpoly':str(p),'factorization':[[str(g),e]for g,e in factors]})
    def enc(A):return [[str(A[i,j])for j in range(A.ncols())]for i in range(A.nrows())]
    return {'status':'EXACT_FINITE_COEFFICIENT_ALGEBRA_DISCOVERY','dimension':d,'standard_basis_monomials':[list(m)for m in mons],'names':names,'multiplication_matrices':[enc(A)for A in M],'characteristic_polynomials':polys,'all_variable_matrices_commute':True}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_finite_affine';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_affine_completion/report.json').read_text());report=calculate(parent['names'],parent['complete_basis']);signal.alarm(0);report['seconds']=time.monotonic()-begin
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'dimension',report['dimension'],'seconds',report['seconds'],flush=True)
    for q in report['characteristic_polynomials']:print(q['variable'],q['factorization'],flush=True)
    return report


if __name__=='__main__':run()
