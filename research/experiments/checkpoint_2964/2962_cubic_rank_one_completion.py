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
zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))
import gzip
with gzip.open('work/2960_cubic_cache.json.gz','rt')as stream:cache=json.load(stream)
def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
basis=[decode(p)for p in cache['basis']];piv=[tuple(m)for m in cache['summary']['pivots']];parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());rows=[]
for i in cache['summary']['pending_sources']:
 r=Laurent(fmpq_mpoly(parent['nonzero_chart_equations'][i]['divided_equation'],ctx));trace=[]
 for j,m in enumerate(piv):
  c=r.coefficient(m)
  if c:r=r-c*basis[j];trace.append([j,c.encode()])
 assert r;rows.append({'source':i,'row':r,'reductions':trace})
first=rows[0]['row'];groups={}
for m,c in first.p.to_dict().items():groups.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
content=None
for dd in groups.values():
 p=ctx.from_dict(dd);content=p if content is None else content.gcd(p)
 if content.total_degree()==0:break
content=content/content.leading_coefficient();primitive=first.p//content;C=Laurent(primitive);quotients=[]
for rec in rows:
 q,r=divmod(rec['row'].p,C.p);assert not r and all(not any(m[:12])for m in q.to_dict());co=Laurent(q,rec['row'].x-C.x,rec['row'].e-C.e);assert not(rec['row']-co*C);quotients.append(co);print('EXACT_CUBIC_RANK_ONE_FACTOR',rec['source'],str(co.p),co.x,co.e,flush=True)
unit=next((i for i,q in enumerate(quotients)if q.unit()),None);report={'status':'EXACT_RANK_ONE_REMAINDER_FACTORIZATION','initial_unit_basis_count':len(basis),'pending_row_count':len(rows),'primitive_row':C.encode(),'factorization_witnesses':[{'source':rec['source'],'reductions':rec['reductions'],'scalar':q.encode()}for rec,q in zip(rows,quotients)],'unit_scalar_index':unit,'unit_scalar_source':rows[unit]['source']if unit is not None else None,'first_parameter_content':str(content),'seconds':time.monotonic()-start}
if unit is not None:report['status']='PASS_COMPLETE_16_CUBIC_SPANNING_ROWS_ON_LAURENT_UNITS';report['primitive_necessary_row_witness']={'source':rows[unit]['source'],'reductions':rows[unit]['reductions'],'unit_multiplier':quotients[unit].inverse_unit().encode()};print('GLOBAL_NECESSARY_PRIMITIVE_CUBIC_BY_UNIT_MULTIPLE',len(C.p),rows[unit]['source'],time.monotonic()-start,flush=True)
Path('work/2962_cubic_rank_one_completion.json').write_text(json.dumps(report,indent=2)+'\n')
