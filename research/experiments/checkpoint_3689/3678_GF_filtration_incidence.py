from pathlib import Path
import json,itertools
from flint import nmod_mat
D=json.load(open('work/3676_generic_GF_point_scheme_input.json'));p=D['p'];R=D['R'];t=D['hyt'][2];roots=[a for a in range(p)if(a*a+t*a+1)%p==0];print('ROOTS',roots,flush=True);assert len(roots)==2
# Matrix of right multiplication by point p, six relation-pairing coordinates.
def M(v):return [[sum(R[4*i+j][col]*v[j]for j in range(4))%p for i in range(4)]for col in range(6)]
def null(A,n):
 B=nmod_mat(A,p);rr,rank=B.rref();a=[[int(c)for c in row]for row in rr.tolist()];piv=[]
 for row in a[:rank]:piv.append(next(i for i,x in enumerate(row)if x))
 out=[]
 for j in range(n):
  if j in piv:continue
  row=[0]*n;row[j]=1
  for k,i in enumerate(piv):row[i]=-a[k][j]%p
  out.append(row)
 return out
u=[[0,1,r,0]for r in roots];MM=[M(v)for v in u];ann=[null(list(map(list,zip(*A))),6)for A in MM];inc=[]
for j in range(2):
 constraints=[]
 for v in ann[j]:constraints.append([sum(v[col]*sum(R[4*i+k][col]*u[1-j][i]for i in range(4))for col in range(6))%p for k in range(4)])
 basis=null(constraints,4);inc.append({'constraints':constraints,'basis':basis});print('INCIDENCE',j,'matrix',constraints,'kernel',basis,flush=True)
rep={'status':'GF_EXPLORATION_ONLY','roots':roots,'rank_Mu':[nmod_mat(A,p).rank()for A in MM],'incidence':inc};Path('work/3678_GF_filtration_incidence.json').write_text(json.dumps(rep,indent=2)+'\n')
