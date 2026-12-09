from pathlib import Path
import json,runpy,itertools,time,math
from flint import fmpq_mpoly,nmod_mat,fmpq_mat
st=time.monotonic();m=runpy.run_path('work/5951_one_pilot_flag_quadric_profiles.py');Q=m['Q'];P=m['P'];L=m['L'];sc=m['sc'];out=[];prime=1009
# Reuse each exact QQ point restriction but profile the degree1 ideal quotient.
for flag in range(3):
 co=L[flag];pv=next(j for j in range(9)if co[j]);free=[j for j in range(9)if j!=pv];wc=m['fmpq_mpoly_ctx'].get(tuple('u'+str(i)for i in range(8)));U=list(wc.gens());z=wc.constant(0);images=[None]*9
 for i,j in enumerate(free):images[j]=U[i]
 images[pv]=-sum((co[j]/co[pv]*images[j]for j in free),z);qq=[q.compose(*images)for q in Q];pp=P.compose(*images);lines=[sum((c*x for c,x in zip(row,images)),z)for row in L];mons=sorted({tuple(w.count(i)for i in range(8))for w in itertools.combinations_with_replacement(range(8),2)});where={e:i for i,e in enumerate(mons)}
 def vec(p):
  v=[0]*36
  for ex,c in p.to_dict().items():v[where[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 a=[vec(q)for q in qq];qr=nmod_mat(a,prime).rank()
 for which in range(3):
  if which==flag:continue
  bv=[vec(lines[which]*u)for u in U];br=nmod_mat(a+bv,prime).rank();N,nn=nmod_mat([[a[j][i]for j in range(15)]+[-bv[j][i]%prime for j in range(8)]for i in range(36)],prime).nullspace();tail=[[int(N[j,c])for j in range(15,23)]for c in range(nn)];R,rr=nmod_mat(tail,prime).rref();piv=[next(j for j in range(8)if R[i,j])for i in range(rr)];remaining=[j for j in range(8)if j not in piv];n=8-rr;ctx=m['fmpq_mpoly_ctx'].get(tuple('s'+str(i)for i in range(n)));S=list(ctx.gens());zz=ctx.constant(0);sub=[None]*8
  for i,j in enumerate(remaining):sub[j]=S[i]
  for i,j in enumerate(piv):sub[j]=-sum((int(R[i,k])*sub[k]for k in remaining),zz)
  qsmall=[q.compose(*sub)for q in qq];psmall=pp.compose(*sub);cm=sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),3)});cw={e:i for i,e in enumerate(cm)}
  def cv(p):
   v=[0]*len(cm)
   for ex,c in p.to_dict().items():v[cw[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
   return v
  src=[q*s for q in qsmall for s in S];r0=nmod_mat([cv(p)for p in src],prime).rank();r1=nmod_mat([cv(p)for p in src]+[cv(psmall)],prime).rank();row={'flag':flag,'remaining_linear':which,'Q2_rank':qr,'linear_colon_dimension':rr,'quotient_variables':n,'Q3_quotient_rank':r0,'Q3_plus_P_rank':r1,'P_in_Q_plus_linear_colon_degree3':r0==r1};out.append(row);print('LINEAR_COLON_PROFILE',row,flush=True)
Path('work/5953_one_flag_linear_colon_profiles.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NOT_CHAR0_PROOF','records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
