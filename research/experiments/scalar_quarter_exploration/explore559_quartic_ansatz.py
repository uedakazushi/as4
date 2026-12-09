exec(open('work/explore527_centers.py').read().replace('range(2,8)','range(2,6)'))
from itertools import product
import json
from pathlib import Path

def reduceword(w):
 vec=[1]
 for deg,k in enumerate(w,1):
  new=[0]*dims[deg]
  for j,c in enumerate(vec):
   if c:
    for ell,d in enumerate(trans[deg][4*j+k]):new[ell]=(new[ell]+c*d)%p
  vec=new
 return vec

def nullcols(M):
 R,rank=M.rref();pivs=[next(k for k in range(M.ncols())if R[j,k])for j in range(rank)];free=[k for k in range(M.ncols())if k not in pivs];out=nmod_mat(M.ncols(),len(free),p)
 for j,k in enumerate(free):
  out[k,j]=1
  for ell,c in enumerate(pivs):out[c,j]=-int(R[ell,k])%p
 return out
records=[]
for name,ws in [('powers',[tuple([a]*4)for a in range(4)]),('square_products',[(a,a,b,b)for a,b in product(range(4),repeat=2)]),('sandwiches',[(a,b,b,a)for a,b in product(range(4),repeat=2)])]:
 C=nmod_mat([reduceword(w)for w in ws],p).transpose();_,rankC=C.rref();print('ANSATZ',name,'IMAGE_DIM',rankC,flush=True)
 for lam in[1,-1,ii,-ii]:
  eq=nmod_mat([[(trans[5][4*k+j][ell]-lam*left[j,k][ell])%p for k in range(dims[4])]for j in range(4)for ell in range(dims[5])],p);ker=nullcols(eq*C);_,rk=(C*ker).rref();print('LAMBDA',lam,'NORMAL_IMAGE_DIM',rk,flush=True)
  if rk:
   records.append({'ansatz':name,'lambda':lam,'words':ws,'coefficient_kernel':[[int(ker[j,k])for j in range(ker.nrows())]for k in range(ker.ncols())]})
Path('work/559_quartic_ansatz.json').write_text(json.dumps(records,indent=2)+'\n')
