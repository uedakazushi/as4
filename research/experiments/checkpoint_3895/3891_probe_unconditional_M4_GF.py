from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));v=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));pr=1009;sample=[2,3,7];cc=[ctx.constant(z)for z in sample];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 pp=sum((fmpq_mpoly(co,pc).compose(*cc)*v[k]for k,co in enumerate(row)if co!='0'),zero);C[i][j]=pp;C[j][i]=-pp
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
sc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));quad=[fmpq_mpoly(s,sc).compose(*v,*cc)for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];P=pf(tuple(range(6)));Ls=[sum((fmpq_mpoly(co,pc).compose(*cc)*v[k]for k,co in enumerate(row)),zero)for row in D['linear_rows']];source=[a*v[i]*v[j]for a in quad for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];targets=[P*L for L in Ls];assert len(source)==1665;monkeys=[]
for tup in itertools.combinations_with_replacement(range(12),4):
 ee=[0]*12
 for j in tup:ee[j]+=1
 monkeys.append(tuple(ee))
pos={m:j for j,m in enumerate(monkeys)}
def vector(f):
 row=[0]*1365
 for m,c in f.to_dict().items():row[pos[m]]=int(c.numerator)*pow(int(c.denominator),-1,pr)%pr
 return row
rows=list(map(vector,source));M=nmod_mat(rows,pr);red,rank=M.rref();piv=[next(j for j in range(1365)if red[i,j])for i in range(rank)];ans=[]
for t in targets:
 rr=vector(t)
 for i,j in enumerate(piv):
  a=rr[j]
  if a:rr=[(c-a*int(red[i,k]))%pr for k,c in enumerate(rr)]
 ans.append(sum(bool(c)for c in rr))
report={'scope':'Finite-field discovery ONLY, no QQ(q) or global necessity claim','parameters':sample,'prime':pr,'source_count':1665,'M4_rank':rank,'M4_quotient_dimension':1365-rank,'P_L_target_remainder_supports':ans,'seconds':time.monotonic()-st};Path('work/3891_unconditional_M4_GF.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
