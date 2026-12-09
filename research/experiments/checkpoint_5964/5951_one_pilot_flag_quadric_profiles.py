from pathlib import Path
import json,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5889_double_surface_conditional_model.json'));lm=json.load(open('work/5900_conditional_parameter_module.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));sc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=list(sc.gens());ss=W+[sc.constant(8),sc.constant(9)];Q=[fmpq_mpoly(p,cx).compose(*ss)for p in d['quadrics']];P=fmpq_mpoly(d['P'],cx).compose(*ss);pc=fmpq_mpoly_ctx.get(('k','tau'));L=[]
for row in lm['targets']:
 rr=[]
 for text in row['linear_coefficients']:rr.append(sum((c*8**int(a)*9**int(b)for(a,b),c in fmpq_mpoly(text,pc).to_dict().items()),fmpq(0)))
 L.append(rr)
out=[]
for flag in range(3):
 co=L[flag];pv=next(j for j in range(9)if co[j]);free=[j for j in range(9)if j!=pv];wc=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8)));U=list(wc.gens());z=wc.constant(0);images=[None]*9
 for i,j in enumerate(free):images[j]=U[i]
 images[pv]=-sum((co[j]/co[pv]*images[j]for j in free),z);qq=[q.compose(*images)for q in Q];pp=P.compose(*images);lines=[sum((c*x for c,x in zip(row,images)),z)for row in L];mons=sorted({tuple(w.count(i)for i in range(8))for w in itertools.combinations_with_replacement(range(8),4)});where={e:i for i,e in enumerate(mons)};prime=1009
 def vec(p):
  v=[0]*330
  for ex,c in p.to_dict().items():v[where[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 src=[q*U[i]*U[j]for q in qq for i in range(8)for j in range(i,8)];rr=nmod_mat([vec(p)for p in src],prime).rank();aug=nmod_mat([vec(p)for p in src]+[vec(pp*l)for l in lines],prime).rank();row={'flag':flag,'Qsource_rank':rr,'augmented_remaining_PL_rank':aug,'remaining2_Q_only_kernel':rr+2-aug};out.append(row);print(row,flush=True)
Path('work/5951_one_pilot_flag_quadric_profiles.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NO_GENERIC_NECESSITY_PROOF','k':8,'tau':9,'records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
