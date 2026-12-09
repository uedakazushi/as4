from pathlib import Path
import json,itertools,time,functools,sys
from flint import nmod_mpoly_ctx,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();p=1009;point=[2,3,7];D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),p);v=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
def num(c):return int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p
def par(ss):return sum(num(c)*functools.reduce(lambda a,b:a*b%p,(pow(x,int(e),p)for x,e in zip(point,ex)),1)for ex,c in fmpq_mpoly(ss,pc).to_dict().items())%p
CC=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);CC[i][j]=q;CC[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 dd={}
 for e,c in fmpq_mpoly(ss,src).to_dict().items():
  key=tuple(int(a)for a in e[:12]);val=num(c)*functools.reduce(lambda a,b:a*b%p,(pow(x,int(z),p)for x,z in zip(point,e[12:])),1);dd[key]=(dd.get(key,0)+val)%p
 Q.append(ctx.from_dict(dd))
P=pf(tuple(range(6)));L=[sum((par(ss)*v[j]for j,ss in enumerate(row)if ss!='0'),zero)for row in D['linear_rows']];source=[q*v[i]*v[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];targets=[P*q for q in L];mons=[]
for inds in itertools.combinations_with_replacement(range(12),4):
 ex=[0]*12
 for j in inds:ex[j]+=1
 mons.append(tuple(ex))
ds=[q.to_dict()for q in source+targets];M=nmod_mat([[int(d.get(m,0))for d in ds]for m in mons],p);R,rank=M.rref();cp=[next(j for j in range(len(ds))if R[i,j])for i in range(rank)];mr=sum(j<len(source)for j in cp);bad=[j-len(source)for j in cp if j>=len(source)];print('GF_ONLY',point,'matrix',M.nrows(),len(source),'rank_source',mr,'rank_augmented',rank,'nonmember_targets',bad,'seconds',time.monotonic()-st,flush=True);Path('work/4044_global_three_L_GF_probe.json').write_text(json.dumps({'scope':'GF proposals only; no characteristiczero membership inferred','point':point,'prime':p,'source_rank':mr,'augmented_rank':rank,'nonmember_targets':bad,'seconds':time.monotonic()-st},indent=2)+'\n')
