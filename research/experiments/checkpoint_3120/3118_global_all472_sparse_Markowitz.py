from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'all472_exact_sources','exec'))
import heapq,gzip,pickle
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
L,zero,one,decode=make_DLC_Laurent_space(ctx)
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];targets=[nn['SS']*f for f in forms]
rows=[L(p).groups().copy()for p in sources+targets];n=len(sources);active=set(range(n));incidence={};traces=[[]for _ in rows];versions=[0]*len(rows);heap=[];basis=[];nodes=[]
for i,row in enumerate(rows[:n]):
 for m in row:incidence.setdefault(m,set()).add(i)

def propose(i):
 row=rows[i]
 if not row:return
 best=None
 for m,c in row.items():
  if not c.unit():continue
  height=max(abs(int(c.p.leading_coefficient().numerator)).bit_length(),int(c.p.leading_coefficient().denominator).bit_length())
  score=(len(row)-1)*max(1,len(incidence.get(m,()))-1)*(1+c.p.total_degree()+abs(c.x)+abs(c.e)+sum(abs(q)for q in c.loc))
  candidate=(score,height,m)
  if best is None or candidate<best:best=candidate
 if best is not None:heapq.heappush(heap,(best[0],best[1],len(row),i,versions[i],best[2]))
for i in active:propose(i)
print('SPARSE_ALL472_MARKOWITZ_READY',len(rows),len(incidence),len(heap),time.monotonic()-start,flush=True)
while heap and time.monotonic()-start<170:
 score,height,width,i,version,m=heapq.heappop(heap)
 if i not in active or version!=versions[i]:continue
 co=rows[i].get(m)
 if co is None or not co.unit():continue
 scale=co.inverse_unit();br={mm:cc*scale for mm,cc in rows[i].items()};assert not(br[m]-one);k=len(basis);basis.append(br);nodes.append({'source':i,'reductions':traces[i],'unit_normalization':scale.encode(),'pivot':list(m)});active.remove(i)
 for mm in rows[i]:incidence[mm].discard(i)
 affected=list(incidence[m]);affected.extend(range(n,n+5));seen_changed=[]
 for h in affected:
  row=rows[h];c=row.get(m)
  if c is None:continue
  if h<n:
   for mm in row:incidence[mm].discard(h)
  row=dict(row);del row[m]
  for mm,b in br.items():
   if mm==m:continue
   z=row.get(mm,zero)-c*b
   if z:row[mm]=z
   else:row.pop(mm,None)
  rows[h]=row;traces[h].append([k,c.encode()]);versions[h]+=1
  if h<n:
   for mm in row:incidence.setdefault(mm,set()).add(h)
   if row:seen_changed.append(h)
   else:active.remove(h)
 for h in seen_changed:propose(h)
 if len(basis)%25==0:print('SPARSE_MARKOWITZ_PIVOT',len(basis),len(active),len(heap),max((len(rows[h])for h in active),default=0),time.monotonic()-start,flush=True)
print('SPARSE_MARKOWITZ_STOP',len(basis),len(active),[len(rows[h])for h in range(n,n+5)],time.monotonic()-start,flush=True)
summary={'status':'WIP_EXACT_QQ_FIXED_DLC_LOCALIZATION_SOURCE_CACHE_NOT_FRESH_ORIGINAL_PROOF','source_count':n,'basis_count':len(basis),'pending_count':len(active),'five_target_residual_widths':[len(rows[h])for h in range(n,n+5)],'seconds':time.monotonic()-start,'method':'Sparse scalar-parameter Markowitz unit pivots; all472globalquartics,55cubicsandoriginal495Pf. No arbitrary parameter inversion.'}
Path('work/3118_sparse_Markowitz_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
with gzip.open('work/3118_sparse_Markowitz_rows.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(summary,st,protocol=5);pickle.dump(nodes,st,protocol=5)
 for row in basis:pickle.dump({m:c.encode()for m,c in row.items()},st,protocol=5)
 pickle.dump(sorted(active),st,protocol=5)
 for h in sorted(active)+list(range(n,n+5)):pickle.dump({'source':h,'reductions':traces[h],'row':{m:c.encode()for m,c in rows[h].items()}},st,protocol=5)
print('SPARSE_MARKOWITZ_DURABLE_CACHE_SAVED',time.monotonic()-start,flush=True)
