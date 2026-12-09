from pathlib import Path
import json,time
from flint import nmod_poly
st=time.monotonic();reports=[]
for stem,dest in [('work/3353_PML_odd_M4','work/3359_PML_odd_popov_prime1'),('work/3355_PML_odd_M4','work/3359_PML_odd_popov_prime2')]:
 lines=Path(stem+'.out').read_text().splitlines();p,n,m=map(int,lines[0].split());rows=[{}for _ in range(n)];zero=nmod_poly([],p)
 for line in lines[1:]:i,j,co=line.split(' ',2);rows[int(i)][int(j)]=nmod_poly(list(map(int,co.strip().strip('[]').split())),p)
 piv=[];degrees=[]
 for row in rows:
  j=max(row,key=lambda j:(row[j].degree(),j));d=row[j].degree();iv=pow(int(row[j][d]),-1,p);piv.append(j);degrees.append(d)
  for k in row:row[k]*=iv
 assert len(set(piv))==n;steps=0
 for rounds in range(100):
  changed=False
  for j in range(n):
   while True:
    opts=[(rows[j].get(pi,zero).degree(),pi,i)for i,pi in enumerate(piv)if i!=j and rows[j].get(pi,zero).degree()>=degrees[i]]
    if not opts:break
    _,pi,i=max(opts);q,r=divmod(rows[j][pi],rows[i][pi]);assert q
    for k,co in rows[i].items():
     val=rows[j].get(k,zero)-q*co
     if val:rows[j][k]=val
     elif k in rows[j]:del rows[j][k]
    changed=True;steps+=1
  if not changed:break
 else:raise RuntimeError('Popov normalization did not converge')
 for j in range(n):
  for i,pi in enumerate(piv):
   if i!=j:assert rows[j].get(pi,zero).degree()<degrees[i]
 out=[f'{p} {n} {m}']
 for i,row in enumerate(rows):
  for j,co in sorted(row.items()):out.append(f'{i} {j} ['+' '.join(str(int(c))for c in co)+']')
 Path(dest+'.out').write_text('\n'.join(out)+'\n');reports.append({'prime':p,'pivots':piv,'degrees':degrees,'row_reductions':steps,'rounds':rounds+1});print('CANONICAL_POPOV_NORMALIZED',reports[-1],flush=True)
Path('work/3359_PML_odd_popov_normalize.json').write_text(json.dumps({'status':'GF_KERNEL_ROW_POPOV_NORMALIZATION_NOT_QQ_PROOF','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
