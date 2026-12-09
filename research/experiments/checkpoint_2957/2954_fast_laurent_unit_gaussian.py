from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zero=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zero.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);full=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)]
class Laurent:
 __slots__=('p','x','e','cache')
 def __init__(self,p,x=0,e=0):
  self.cache=None
  if not p:self.p=p;self.x=0;self.e=0;return
  content=p.term_content().monoms()[0];a=int(content[-2]);b=int(content[-1]);self.p=p if not(a or b)else p//(g[-2]**a*g[-1]**b);self.x=int(x+a);self.e=int(e+b)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return Laurent(-self.p,self.x,self.e)
 def __add__(self,other):
  if not self:return other
  if not other:return self
  a=min(self.x,other.x);b=min(self.e,other.e);p=self.p*g[-2]**(self.x-a)*g[-1]**(self.e-b)+other.p*g[-2]**(other.x-a)*g[-1]**(other.e-b);return Laurent(p,a,b)
 def __sub__(self,other):return self+-other
 def __mul__(self,other):return Laurent(self.p*other.p,self.x+other.x,self.e+other.e)
 def groups(self):
  if self.cache is None:
   dd={}
   for m,c in self.p.to_dict().items():dd.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
   self.cache={m:Laurent(ctx.from_dict(co),self.x,self.e)for m,co in dd.items()}
  return self.cache
 def coefficient(self,m):
  if self.cache is not None:return self.cache.get(m,zerolp)
  if not self.p:return zerolp
  low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2;prefix=self.p.monomial(middle)[:12]
   if prefix>m:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   monomial=self.p.monomial(low)
   if monomial[:12]!=m:break
   dd[(0,)*12+monomial[-2:]]=self.p.coefficient(low);low+=1
  return Laurent(ctx.from_dict(dd),self.x,self.e)if dd else zerolp
 def unit(self):return bool(self.p)and len(self.p)==1 and next(iter(self.p.to_dict()))==(0,)*14
 def inverse_unit(self):
  assert self.unit();return Laurent(ctx.constant(1/self.p.leading_coefficient()),-self.x,-self.e)
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e}
zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1));R=[];F=[];piv=[];dag=[];equations=[];seen=set();stats={'source_rows':495,'processed':0,'deferred':0,'zero_rows':0,'row_operations':0,'passes':0}
done_sources=set();column_frequency={}
for poly in zero:
 for mon in set(m[:12]for m in poly.to_dict()):column_frequency[mon]=column_frequency.get(mon,0)+1
def coefficient_height(co):
 q=co.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
pending=[{'source':i,'r':Laurent(zero[i]),'f':Laurent(full[i]),'reductions':[],'last_basis':0}for i in sorted(range(495),key=lambda i:len(zero[i]))]
def save():
 out={'status':'BOUNDED_EXACT_QQ_LAURENT_UNIT_PIVOT_ELIMINATION','scope':'Only xi*eta nonzero; only Laurent monomial units inverted. No P inversion. Original nonzero-chart coverage NOT asserted.','source_common_eta_power':K,'source_normalizations':[[a,str(b)]for a,b in norm],'statistics':stats,'basis_count':len(R),'basis_pivots':[[int(v)for v in m]for m in piv],'basis_DAG':dag,'necessary_equations':equations,'pending_sources':sorted(set(range(495))-done_sources),'done_sources':sorted(done_sources),'seconds':time.monotonic()-start};Path('work/2954_fast_laurent_unit_gaussian.json').write_text(json.dumps(out,indent=2)+'\n')
import gzip
with gzip.open('work/2952_resumed_laurent_unit_basis_cache.json.gz','rt')as stream:cache=json.load(stream)
assert cache['status']=='LAURENT_UNIT_GAUSSIAN_RESEARCH_CACHE';parent=cache['summary'];assert parent['source_common_eta_power']==K
def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
R=[decode(p)for p in cache['zero_basis']];F=[decode(p)for p in cache['full_basis']];piv=[tuple(m)for m in parent['basis_pivots']];dag=parent['basis_DAG'].copy();equations=parent['necessary_equations'].copy();seen={r['divided_equation']for r in equations};done_sources=set(parent['done_sources']);stats=parent['statistics'].copy();stats['passes']=0
pending=[{'source':i,'r':Laurent(zero[i]),'f':Laurent(full[i]),'reductions':[],'last_basis':0}for i in sorted(set(range(495))-done_sources,key=lambda i:len(zero[i]))]
print('RESUME_LAURENT_UNIT_BASIS',len(R),len(pending),time.monotonic()-start,flush=True)
for passno in range(4):
 before=len(R);remaining=[];stats['passes']=passno+1
 for rec in pending:
  r,f=rec['r'],rec['f'];red=rec['reductions'];capped=False;next_basis=rec['last_basis']
  for j in range(rec['last_basis'],len(R)):
   c=r.coefficient(piv[j])
   if time.monotonic()-start>150 or(c and len(c.p)*len(F[j].p)>300000):capped=True;break
   if c:r=r-c*R[j];f=f-c*F[j];red.append([j,c.encode()]);stats['row_operations']+=1
   next_basis=j+1
   if not r:break
   if len(r.p)>15000 or len(f.p)>30000:capped=True;break
  if not r:
   stats['zero_rows']+=1
   if f:
    sv=int(min(m[11]for m in f.p.to_dict()));assert sv>=1;q=f.p//g[11]**sv;lc=q.leading_coefficient();q=q/lc
    if str(q)not in seen:seen.add(str(q));equations.append({'source':rec['source'],'reductions':red,'full_lift_xi_shift':f.x,'full_lift_eta_shift':f.e,'u11_valuation':sv,'rational_leading_coefficient':str(lc),'divided_equation':str(q)});print('LAURENT_UNIT_EXACT_NECESSITY',len(equations),len(q),len(R),time.monotonic()-start,flush=True)
   stats['processed']+=1;done_sources.add(rec['source']);continue
  units=[]if capped else[(abs(c.x)+abs(c.e),m,c)for m,c in r.groups().items()if c.unit()]
  if not units:rec.update(r=r,f=f,reductions=red,last_basis=(next_basis if capped else len(R)));remaining.append(rec)
  else:
   _,m,c=min(units,key=lambda v:(coefficient_height(v[2]),column_frequency.get(v[1],9999),v[0],v[1]));scale=c.inverse_unit();r=r*scale;f=f*scale;assert r.coefficient(m).encode()==one.encode();fzero=Laurent(ctx.from_dict({a:b for a,b in f.p.to_dict().items()if not a[11]}),f.x,f.e);assert not(fzero-r*Laurent(g[-1]**K));R.append(r);F.append(f);piv.append(m);dag.append({'source':rec['source'],'reductions':red,'unit_normalization':scale.encode()});stats['processed']+=1;done_sources.add(rec['source'])
  if stats['processed']%25==0:print('LAURENT_UNIT_ROW_PROGRESS',stats['processed'],len(R),len(remaining),stats['row_operations'],time.monotonic()-start,flush=True);save()
  if time.monotonic()-start>150:remaining.extend(pending[pending.index(rec)+1:]);break
 pending=remaining;stats['deferred']=len(pending);save();print('LAURENT_UNIT_PASS_DONE',passno+1,len(R),len(pending),len(equations),time.monotonic()-start,flush=True)
 if not pending or len(R)==before or time.monotonic()-start>150:break
save();print('LAURENT_UNIT_GAUSSIAN_DONE',len(R),len(pending),len(equations),time.monotonic()-start,flush=True)
import gzip
with gzip.open('work/2954_fast_laurent_unit_basis_cache.json.gz','wt',compresslevel=3)as stream:json.dump({'status':'LAURENT_UNIT_GAUSSIAN_RESEARCH_CACHE','zero_basis':[p.encode()for p in R],'full_basis':[p.encode()for p in F],'summary':json.loads(Path('work/2954_fast_laurent_unit_gaussian.json').read_text())},stream)
