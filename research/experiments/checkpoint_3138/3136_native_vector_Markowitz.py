from pathlib import Path
prefix=Path('work/3130_second_colon49_generic_fiber_rank.py').read_text().split('prime=1000000007;point=(3,5)')[0]
exec(compile(prefix,'all_proved_necessary_sources','exec'))
import heapq,copy
from flint import fmpq
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
Laurent,zero,one,decode=make_DLC_Laurent_space(ctx);raw=[p for ix,p in nn['sources']];all_sources=raw+[C*g[j]for C in cubics for j in range(12)]+[C*g[j]for C in C49 for j in range(12)]+quartics
assert len(all_sources)==2215
rows=[];descriptors=[];seen=set()
for i,p in enumerate(all_sources):
 lp=Laurent(p);p=lp.p/lp.p.leading_coefficient();key=str(p)
 if key in seen:continue
 seen.add(key);rows.append(Laurent(p));descriptors.append(i)
del seen
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]]
rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text())
def param(expr):return ctx.from_dict({(0,)*12+tuple(map(int,m)):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),xi,eta,domain=s.QQ).terms()})
for j in [0,2,5,6,10]:
 expr=s.cancel(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));scale=eta if j==0 else s.Integer(1);a=s.cancel(scale*s.diff(expr,t));b=s.cancel(scale*expr.subs(t,0));forms.append(param(scale)*g[j]-param(a)*g[9]-param(b)*g[11])
assert len(forms)==10;targets=[Laurent(nn['SS']*f)for f in forms];initial_target=[q.encode()for q in targets];active=set(range(len(rows)));versions=[0]*len(rows);heap=[(len(r.p),i,0)for i,r in enumerate(rows)];heapq.heapify(heap);basis=[];nodes=[];stage=time.monotonic();deferred=set();updates=0
print('NATIVE_VECTOR_MARKOWITZ_START',len(rows),len(forms),time.monotonic()-start,flush=True)
while heap and time.monotonic()-stage<170:
 size,i,version=heapq.heappop(heap)
 if i not in active or version!=versions[i]:continue
 row=rows[i];units=[]
 for m,c in row.groups().items():
  if c.unit():
   q=c.p.leading_coefficient();height=max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());units.append((height,c.p.total_degree()+abs(c.x)+abs(c.e)+sum(abs(k)for k in c.loc),m,c))
 if not units:deferred.add(i);continue
 _,_,mon,co=min(units,key=lambda z:z[:3]);scale=co.inverse_unit();br=row*scale;assert not(br.coefficient(mon)-one);k=len(basis);basis.append(br);nodes.append({'source':i,'pivot':list(map(int,mon)),'unit_normalization':scale.encode()});active.remove(i);deferred.discard(i)
 for h in list(active):
  c=rows[h].coefficient(mon)
  if not c:continue
  r=rows[h]-c*br;updates+=1;rows[h]=r;versions[h]+=1
  if not r:active.remove(h);deferred.discard(h)
  elif len(r.p)<=250000:heapq.heappush(heap,(len(r.p),h,versions[h]));deferred.discard(h)
  else:deferred.add(h)
 for h,r in enumerate(targets):
  c=r.coefficient(mon)
  if c:targets[h]=r-c*br
 if len(basis)%25==0:print('NATIVE_VECTOR_UNIT_PIVOT',len(basis),len(active),len(deferred),updates,max((len(rows[h].p)for h in active),default=0),[len(q.p)for q in targets],time.monotonic()-stage,flush=True)
summary={'status':'EXACT_QQ_FIXED_DLC_NATIVE_VECTOR_MARKOWITZ_CACHE_NOT_FRESH_ORIGINAL_PROOF','source_descriptors':descriptors,'source_generation_order':['original495Pf','55globalCtimes12','49provedDLCsecondcolonCtimes12','472globalQ'],'basis_count':len(basis),'basis_DAG':nodes,'active_sources':sorted(active),'deferred_sources':sorted(deferred),'target_forms':[str(f)for f in forms],'target_initials':initial_target,'target_residual_terms':[len(q.p)for q in targets],'only_parameter_units':['xi','eta','D','L','C'],'stage_seconds':time.monotonic()-stage,'method':'Native full polynomial vector updates; shortest numerator and small unit coefficient selection. No Python scalar-coefficient inner update loop.'};Path('work/3136_native_vector_Markowitz.json').write_text(json.dumps(summary,indent=2,default=int)+'\n');print('NATIVE_VECTOR_MARKOWITZ_STOP',summary['basis_count'],len(active),summary['target_residual_terms'],summary['stage_seconds'],flush=True)
path=Path('work/3136_native_vector_Markowitz.binary.gz');temp=Path(str(path)+'.tmp')
with gzip.open(temp,'wb',compresslevel=1)as st:
 pickle.dump(summary,st,protocol=5)
 for r in basis:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 for h in sorted(active):
  r=rows[h];pickle.dump((h,codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 for r in targets:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
temp.replace(path);print('NATIVE_VECTOR_MARKOWITZ_CACHE_SAVED',path.stat().st_size,time.monotonic()-start,flush=True)
