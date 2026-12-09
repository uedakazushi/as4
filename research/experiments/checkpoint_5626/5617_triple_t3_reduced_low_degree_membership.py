from pathlib import Path
import json,itertools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
st=time.monotonic();lit=json.load(open('work/5616_triple_t3_six_variable.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(6)));z=ctx.gens();Q=[fmpq_mpoly(s,ctx)for s in lit['Q']];Phi=[fmpq_mpoly(s,ctx)for s in lit['Phi']];P=fmpq_mpoly(lit['P_scaled'],ctx)
def membership(sources,targets):
 mons=sorted({ex for q in sources+targets for ex in q.monoms()});where={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(len(mons),len(sources));B=fmpq_mat(len(mons),len(targets))
 for j,q in enumerate(sources):
  for ex,c in q.to_dict().items():A[where[ex],j]=c
 for j,q in enumerate(targets):
  for ex,c in q.to_dict().items():B[where[ex],j]=c
 aug=fmpq_mat([[A[i,j]for j in range(A.ncols())]+[B[i,j]for j in range(B.ncols())]for i in range(A.nrows())]);R,r=aug.rref();pivs=[next(j for j in range(R.ncols())if R[i,j])for i in range(r)];inside=all(j<len(sources)for j in pivs)
 if not inside:return {'inside':False,'source_shape':[A.nrows(),A.ncols()],'augmented_rank':r}
 X=fmpq_mat(len(sources),len(targets))
 for i,j in enumerate(pivs):
  for k in range(len(targets)):X[j,k]=R[i,len(sources)+k]
 assert A*X==B
 return {'inside':True,'source_shape':[A.nrows(),A.ncols()],'augmented_rank':r,'coefficients':[[str(X[i,j])for j in range(X.ncols())]for i in range(X.nrows())]}
a=membership([q*zz for q in Q for zz in z],[P]);print('REDUCED_DEGREE3',a['inside'],a['source_shape'],time.monotonic()-st,flush=True)
res={'P_in_reduced_Q_times_z':a}
if not a['inside']:
 pairs=[z[i]*z[j]for i in range(6)for j in range(i,6)];b=membership([q*m for q in Q for m in pairs]+Phi,[P*zz for zz in z]);res['all6_Pz_in_reduced_degree4']=b;print('REDUCED_DEGREE4_ALL6',b['inside'],b['source_shape'],time.monotonic()-st,flush=True)
res['seconds']=time.monotonic()-st;Path('work/5617_triple_t3_reduced_low_degree_membership.json').write_text(json.dumps(res,indent=2)+'\n')
