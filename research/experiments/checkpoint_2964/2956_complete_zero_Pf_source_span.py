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
import gzip,hashlib
with gzip.open('work/2954_fast_laurent_unit_basis_cache.json.gz','rt')as stream:cache=json.load(stream)
parent=cache['summary'];checked=json.loads(Path('work/2955_full_original_unit_basis_replay.json').read_text());assert checked['status']=='PASS_FRESH_ORIGINAL_KERNEL_AND_PARTIAL_LAURENT_UNIT_GAUSSIAN_DAG'and checked['basis_rows']==464 and checked['necessary_equations']==27
basis=[Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])for v in cache['zero_basis']];piv=[tuple(m)for m in parent['basis_pivots']];sources1={rec['source']for rec in parent['basis_DAG']};sources2={rec['source']for rec in parent['necessary_equations']};assert len(sources1)==464 and len(sources2)==27 and not(sources1&sources2);missing=sorted(set(range(495))-sources1-sources2);assert len(missing)==4;records=[]
for i in missing:
 r=Laurent(zero[i]);red=[]
 for j,pivot in enumerate(piv):
  c=r.coefficient(pivot)
  if c:r=r-c*basis[j];red.append([j,c.encode()])
 assert not r;records.append({'source':i,'reductions':red});print('REMAINING_ORIGINAL_ZERO_PF_SOURCE_SPAN_PASS',i,len(red),time.monotonic()-start,flush=True)
report={'status':'PASS_COMPLETE_ORIGINAL_ZERO_PF_COEFFICIENT_MODULE_ON_XI_ETA_UNITS','source_count':495,'rank':464,'basis_pivot_block':'unit upper triangular','basis_and27source_memberships_predecessor':'work/2955_full_original_unit_basis_replay.json','predecessor_sha256':hashlib.sha256(Path('work/2955_full_original_unit_basis_replay.json').read_bytes()).hexdigest(),'module_DAG_sha256':hashlib.sha256(Path('work/2954_fast_laurent_unit_gaussian.json').read_bytes()).hexdigest(),'remaining4source_memberships':records,'scope':'Exact row module of original eight-Pfaffian polynomials restricted to originalu11zero; coefficients Laurent inxi,eta. Not originalcandidateclassification.','seconds':time.monotonic()-start};Path('work/2956_complete_zero_Pf_source_span.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-start,flush=True)
