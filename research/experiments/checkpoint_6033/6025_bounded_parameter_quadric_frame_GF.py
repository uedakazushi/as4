from pathlib import Path
import json,itertools,time,sys
from flint import nmod_mpoly_ctx,nmod_mpoly,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ka=int(sys.argv[1])if len(sys.argv)>1 else 3;tb=int(sys.argv[2])if len(sys.argv)>2 else 2;prime=469762049;ctx=nmod_mpoly_ctx.get(('k','tau'),prime);zero=ctx.constant(0);data=json.load(open('work/6018_quadric_double_kernel_GF_verified.json'));N=[[nmod_mpoly(s,ctx)for s in row]for row in data['left_annihilator_columns']];powers=list(itertools.product(range(ka+1),range(tb+1)));nu=45*len(powers);eq={}
for q,col in enumerate(N):
 for r,p in enumerate(col):
  for ex,c in p.to_dict().items():
   for t,(a,b)in enumerate(powers):eq.setdefault((q,int(ex[0])+a,int(ex[1])+b),{})[r*len(powers)+t]=int(c)
print('BOUNDED_Q_FRAME_LINEAR_SYSTEM',ka,tb,'equations',len(eq),'unknowns',nu,'seconds',time.monotonic()-st,flush=True)
rows=[]
for key,dd in sorted(eq.items()):
 row=[0]*nu
 for j,c in dd.items():row[j]=c
 rows.append(row)
A=nmod_mat(rows,prime);del rows;K,nullity=A.nullspace();print('BOUNDED_Q_FRAME_NULLITY',nullity,'seconds',time.monotonic()-st,flush=True);vectors=[]
for j in range(nullity):
 vector=[]
 for r in range(45):vector.append(ctx.from_dict({powers[t]:int(K[r*len(powers)+t,j])for t in range(len(powers))if K[r*len(powers)+t,j]}))
 for l in N:assert not sum((a*b for a,b in zip(l,vector)),zero)
 vectors.append(vector)
values=[[int(p(8,9))for p in col]for col in vectors];rank=nmod_mat(values,prime).rank()if values else 0

def complexity(col):return(max((int(p.degrees()[1])for p in col if p),default=-1),max((int(p.degrees()[0])for p in col if p),default=-1),sum(len(p)for p in col))
order=sorted(range(len(vectors)),key=lambda j:complexity(vectors[j]));evalM=nmod_mat([[values[j][r]for j in order]for r in range(45)],prime);R,rr=evalM.rref();assert rr==rank;selected=[order[next(j for j in range(nullity)if R[i,j])]for i in range(rank)]
report={'status':'GF_FUNCTION_FIELD_BOUNDED_PARAMETER_QUADRIC_SUBSPACE_ONLY_NOT_CHAR0','prime':prime,'bounds':[ka,tb],'unknowns':nu,'equations':len(eq),'constant_kernel_dimension':nullity,'field_rank_at_8_9':rank,'selected_kernel_indices':selected,'selected_profiles':[complexity(vectors[j])for j in selected],'quadric_coefficient_columns':[[str(p)for p in vectors[j]]for j in selected],'all_kernel_columns':[[str(p)for p in col]for col in vectors],'seconds':time.monotonic()-st};Path('work/6025_bounded_quadric_frame_'+str(ka)+'_'+str(tb)+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'fieldrank',rank,'profiles',report['selected_profiles'],'seconds',report['seconds'],flush=True)
