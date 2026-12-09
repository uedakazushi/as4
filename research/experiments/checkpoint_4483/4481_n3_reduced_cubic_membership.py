from pathlib import Path
import sys,json,time
sys.path.insert(0,'work')
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat,fmpq_mat
from importlib import import_module
fixed_sources=import_module('4481_fixed_formI_QQ_sources').fixed_sources
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)));u=list(ctx.gens());a=fmpq(6,5)*(u[3]-2*u[5]+u[7]);V=[a,u[0],-a,u[1],u[2],u[3],u[4],u[5],u[6],u[7],a,u[8]];data=fixed_sources(Path.cwd(),[fmpq(3),fmpq(3),fmpq(0)],ctx,V);assert not any(data['L']);source=[q*z for q in data['Q']for z in u];target=data['P'];ds=[z.to_dict()for z in source+[target]];rows=sorted({r for d in ds for r in d});p=1000000007
mod=lambda c:int(c.numerator)*pow(int(c.denominator),-1,p)%p
M=nmod_mat([[mod(d.get(r,fmpq(0)))for d in ds]for r in rows],p);R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];spiv=[j for j in piv if j<135];member=135 not in piv;out={'status':'GF_PROPOSAL_ONLY','rows':len(rows),'source_rank':len(spiv),'augmented_rank':rank,'P_member_GF':member};print(out,flush=True)
if member:
 B=nmod_mat([[mod(ds[j].get(r,fmpq(0)))for r in rows]for j in spiv],p);E,rk=B.rref();rids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rk)];A=fmpq_mat([[ds[j].get(rows[i],fmpq(0))for j in spiv]for i in rids]);T=fmpq_mat([[ds[-1].get(rows[i],fmpq(0))]for i in rids]);X=A.solve(T,algorithm='dixon');acc=-target
 for i,j in enumerate(spiv):acc+=X[i,0]*source[j]
 assert not acc;out.update(status='PASS_EXACT_QQ_P_IN_REDUCED_Q_TIMES_LINEAR',source_basis_indices=spiv,coefficients=[str(X[i,0])for i in range(rk)],P_terms=len(target.to_dict()),seconds=time.monotonic()-st);print(out['status'],out['seconds'],flush=True)
Path('work/4481_n3_reduced_cubic_literal.json').write_text(json.dumps(out,indent=2)+'\n')
