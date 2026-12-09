from pathlib import Path
import json,itertools,time
from flint import nmod_mpoly_ctx,nmod_mat
source=Path('work/3642_conditional_reduced_Hilbert.py').read_text();exec(compile(source[:source.index('out=[]')],'fresh_reduced_conditional_data','exec'));out=[]
for boundary in [False,True]:
 if boundary:
  zc=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free[:-1]),p,ordering='lex');gv=zc.gens();polys=[q.compose(*gv,zc.constant(0))for q in qr+pr];nv=8
 else:zc=rc;gv=rv;polys=qr+pr;nv=9
 cols=[];meta=[]
 for k,q in enumerate(polys):
  dd=2 if k<15 else 0
  for ii in itertools.combinations_with_replacement(range(nv),dd):
   f=q
   for j in ii:f*=gv[j]
   cols.append(f);meta.append([k,list(ii)])
 mons=[]
 for ii in itertools.combinations_with_replacement(range(nv),4):
  ex=[0]*nv
  for j in ii:ex[j]+=1
  mons.append(tuple(ex))
 where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(cols),p)
 for j,q in enumerate(cols):
  for m,c in q.to_dict().items():A[where[m],j]=int(c)
 R,r=A.rref();pc=[]
 for i in range(r):pc.append(next(j for j in range(R.ncols())if R[i,j]))
 RT,rt=A.transpose().rref();prr=[]
 for i in range(rt):prr.append(next(j for j in range(RT.ncols())if RT[i,j]))
 det=int(nmod_mat([[int(A[i,j])for j in pc]for i in prr],p).det());assert det
 rep={'boundary_v11_zero':boundary,'shape':[A.nrows(),A.ncols()],'rank':r,'minor_rows':prr,'minor_columns':pc,'minor_determinant_mod_prime':det};out.append(rep);print({k:v for k,v in rep.items()if k not in['minor_rows','minor_columns']},flush=True)
Path('work/3646_conditional_projective_minors.json').write_text(json.dumps({'prime':p,'point':point,'free_coordinates':free,'degree':4,'records':out},indent=2)+'\n')
