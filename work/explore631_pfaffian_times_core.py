exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
from flint import nmod_mat
p=pf(tuple(range(6)));core_indices=[4,10,12,13,18,21,25,33,36,42];basis=Path('work/626_rational_candidate.txt').read_text().strip().split(',');core=[RR.from_expr(s.sympify(basis[j].replace('^','**'),locals=dict(zip(map(str,symbols),symbols))))for j in core_indices];targets=[p*q for q in core];grades=[]
for j in indices:
 w=D['weights'][j];grades.append(1 if w==[1,1,1,1]else(1+w.index(2)-w.index(0))%4)
charge=lambda mon:sum(a*b for a,b in zip(mon,grades))%4
reports=[]
for cc in range(4):
 sel=[];parents=[]
 for j,pp in enumerate(polys):
  for k,mm in enumerate([RR.one]+gens):
   qq=pp*mm;cs={charge(mon)for mon in qq};assert len(cs)==1
   if next(iter(cs))==cc:sel.append(qq);parents.append((j,k))
 mons=sorted({mon for pp in sel for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};prime=1009;rows=[]
 for pp in sel:
  row=[0]*len(mons)
  for mon,co in pp.items():row[mi[mon]]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
  rows.append(row)
 print('MATRIX',cc,len(rows),len(mons),flush=True);mat=nmod_mat(rows,prime);echelon,rank=mat.rref();pivots=[next(k for k in range(len(mons))if echelon[j,k])for j in range(rank)];checks=[]
 for ind,tar in zip(core_indices,targets):
  cs={charge(mon)for mon in tar};assert len(cs)==1
  if next(iter(cs))!=cc:continue
  row=[0]*len(mons);outside=False
  for mon,co in tar.items():
   if mon not in mi:outside=True;break
   row[mi[mon]]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
  if outside:ok=False
  else:
   mult=[row[k]for k in pivots]+[0]*(len(sel)-rank);ok=nmod_mat([mult],prime)*echelon==nmod_mat([row],prime)
  checks.append((ind,ok));print('CORE',ind,'P_TIMES_MEMBERSHIP',ok,flush=True)
 reports.append({'charge':cc,'rank':rank,'rows':len(sel),'cols':len(mons),'core_checks':checks});Path('work/631_p_times_core.json').write_text(json.dumps(reports,indent=2)+'\n')
