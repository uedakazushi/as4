from pathlib import Path
import re,json
from flint import nmod_poly
lines=Path('work/3844_axis_V4_selected_kernel.out').read_text().splitlines();p,nr,nc=map(int,lines[0].split());assert nr==3;rows=[{}for _ in range(3)];Z=nmod_poly([],p)
for line in lines[1:]:
 m=re.fullmatch(r'(\d+) (\d+) \[([^]]*)\]',line);rows[int(m[1])][int(m[2])]=nmod_poly(list(map(int,m[3].split())),p)
def scale(row,c):return{j:q*c for j,q in row.items()if q*c}
def sub(a,fac,b):
 out=dict(a)
 for j,q in b.items():
  v=out.get(j,Z)-fac*q
  if v:out[j]=v
  elif j in out:del out[j]
 return out
r2=next(row for row in rows if nc-3 not in row and nc-2 not in row);assert r2[nc-1].degree()==0;r2=scale(r2,pow(int(r2[nc-1][0]),-1,p));work=[sub(row,row.get(nc-1,Z),r2)for row in rows];r0=next(row for row in work if nc-3 in row);assert r0[nc-3].degree()==0;r0=scale(r0,pow(int(r0[nc-3][0]),-1,p));r1=next(row for row in work if nc-2 in row);assert r1[nc-2].degree()==1 and not r1[nc-2][0];r1=scale(r1,pow(int(r1[nc-2][1]),-1,p));out=[]
for i,(row,d)in enumerate(zip([r0,r1,r2],[0,1,0])):
 rr={str(j):[int(c)for c in q.coeffs()]for j,q in row.items()if q}
 for j,powx in enumerate([0,1,0]):assert rr.get(str(nc-3+j),[])==([0]*powx+[1]if i==j else[])
 out.append(rr);print('V4_CANONICAL_TARGET',i,'sourceentries',len(rr)-1,'scalarcoeffs',sum(sum(bool(c)for c in q)for j,q in rr.items()if int(j)<nc-3),'maxdeg',max(len(q)-1 for q in rr.values()),flush=True)
Path('work/3851_axis_V4_canonical_target_relations.json').write_text(json.dumps({'status':'GF_ONLY_NOT_QQ_PROOF','prime':p,'target_start':nc-3,'target_powers_x':[0,1,0],'rows':out},indent=2)+'\n')
s=Path('work/3830_recover_axis_QQ_relations.py').read_text().replace('work/3828_axis_QQ_prefix.json.state','work/3842_axis_V4_QQ_prefix.json.state').replace('work/3829_axis_canonical_target_relations.json','work/3851_axis_V4_canonical_target_relations.json').replace('work/3830_axis_QQ_relation_','work/3852_axis_V4_QQ_relation_');Path('work/3852_recover_V4_QQ_relations.py').write_text(s)
