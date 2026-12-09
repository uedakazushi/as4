"""Exploration: parameter-polynomial elimination with sparse pivots and row contents."""
import json,time
from pathlib import Path
import flint
start=time.monotonic();src=json.load(open('work/292_ss_chart.json'));names=['x','y']+src['variables'];A=flint.fmpq_mpoly_ctx.get(names);aa=A.gens();B=flint.fmpq_mpoly_ctx.get(['x','y']);one=B.constant(1);zero=B.constant(0);loc=dict(zip(names,aa));cols=[]
polys=src['pfaffians']+[v+'*('+src['H'][0]+')'for v in ['z1','z2','z3','z5','z9']]
for q in polys:
 assert '/'not in q
 p=eval(q,{'__builtins__':{}},loc);groups={}
 for m,c in p.terms():groups.setdefault(m[2:],{})[m[:2]]=c
 cols.append({m:B.from_dict(d)for m,d in groups.items()})
mons=sorted(set(m for d in cols for m in d));rows={i:{j:cols[j][m]for j in range(len(cols))if m in cols[j]}for i,m in enumerate(mons)};remaining=set(range(165));record=[]
print('DATA_READY',len(rows),len(cols),time.monotonic()-start,flush=True)
def norm(row):
 vals=list(row.values());g=vals[0]
 for v in vals[1:]:
  g=g.gcd(v)
  if g.is_constant():break
 if not g.is_constant():row={j:v/g for j,v in row.items()}
 scalar=next(iter(row.values())).leading_coefficient()
 return {j:v/scalar for j,v in row.items()}
for step in range(165):
 nn={j:0 for j in remaining}
 for row in rows.values():
  for j in row:
   if j in remaining:nn[j]+=1
 best=None
 for i,row in rows.items():
  for j,p in row.items():
   if j not in remaining:continue
   score=(len(row)-1)*(nn[j]-1)*(len(p)+1)*(p.total_degree()+1)**2
   if best is None or score<best[0]:best=(score,i,j)
 if best is None:break
 _,i,j=best;pr=norm(rows.pop(i));p=pr[j];remaining.remove(j);record.append((j,pr))
 for k,row in list(rows.items()):
  if j not in row:continue
  a=row[j];keys=set(row)|set(pr);rr={c:p*row.get(c,zero)-a*pr.get(c,zero)for c in keys if c!=j};rr={c:v for c,v in rr.items()if v};rows[k]=norm(rr)if rr else {}
 if step%3==0:
  vals=[p for r in rows.values()for p in r.values()];print('PIVOT',step,'rc',i,j,'degree',max((p.total_degree()for p in vals),default=0),'terms',sum(len(p)for p in vals),'seconds',time.monotonic()-start,flush=True)
 if step%10==0:
  Path('work/294_sparse_normalized_progress.json').write_text(json.dumps({'pivots':len(record),'last_row':i,'last_col':j,'elapsed':time.monotonic()-start})+'\n')
assert all(not row for row in rows.values()),'Targets not in generic span'
Path('work/294_sparse_normalized_triangular.json').write_text(json.dumps({'monomials':[[int(v)for v in m]for m in mons],'pivots':[{'column':j,'row':{str(k):str(v)for k,v in r.items()}}for j,r in record],'free_columns':sorted(remaining)},indent=2)+'\n');print('TRIANGULAR_SUCCESS',len(record),time.monotonic()-start,flush=True)
