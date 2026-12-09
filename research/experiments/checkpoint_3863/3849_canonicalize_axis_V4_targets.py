from pathlib import Path
import re,json
from flint import nmod_mat,nmod_poly
lines=Path('work/3844_axis_V4_selected_kernel.out').read_text().splitlines();p,nr,nc=map(int,lines[0].split());assert nr==3;row=[{}for _ in range(3)]
for line in lines[1:]:
 m=re.fullmatch(r'(\d+) (\d+) \[([^]]*)\]',line);i,j=int(m[1]),int(m[2]);row[i][j]=nmod_poly(list(map(int,m[3].split())),p)
A=nmod_mat(3,3,p)
for i in range(3):
 for j,d in enumerate([2,1,0]):
  q=row[i].get(nc-3+j,nmod_poly([],p));assert all(not q[e]for e in range(len(q))if e!=d);A[i,j]=q[d]
inv=A.inv();out=[]
for i in range(3):
 rr={}
 for j in set().union(*(r.keys()for r in row)):
  pp=sum((int(inv[i,k])*row[k].get(j,nmod_poly([],p))for k in range(3)),nmod_poly([],p))
  if pp:rr[str(j)]=[int(c)for c in pp.coeffs()]
 for j,d in enumerate([2,1,0]):assert rr.get(str(nc-3+j),[])==([0]*d+[1]if i==j else[])
 out.append(rr);print('CANONICAL_AXIS_TARGET',i,'nonzero_source_entries',len(rr)-1,'scalar_source_unknowns',sum(sum(c!=0 for c in v)for j,v in rr.items()if int(j)<nc-3),flush=True)
Path('work/3849_axis_V4_canonical_target_relations.json').write_text(json.dumps({'status':'GF_ONLY_CANONICAL_TARGET_POLY_WEIGHTS_NOT_QQ_PROOF','prime':p,'target_start':nc-3,'target_powers_x':[2,1,0],'rows':out},indent=2)+'\n')
