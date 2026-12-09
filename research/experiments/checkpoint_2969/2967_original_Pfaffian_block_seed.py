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

def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
def evaluate(row,pivot):
 if isinstance(pivot,tuple):return row.coefficient(pivot)
 return sum((w*row.coefficient(m)for m,w in pivot['weights']),zerolp)
def encodepivot(p):return {'kind':'coordinate','monomial':list(map(int,p))}if isinstance(p,tuple)else{'kind':'functional','weights':[[list(map(int,m)),q.encode()]for m,q in p['weights']]}
with gzip.open('work/2954_fast_laurent_unit_basis_cache.json.gz','rt')as stream:foundation=json.load(stream)
with gzip.open('work/2960_cubic_cache.json.gz','rt')as stream:cub=json.load(stream)
B=[decode(p)for p in cub['basis']];piv=[tuple(m)for m in cub['summary']['pivots']];C=decode(json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text())['primitive_row']);B.append(C);functional=json.loads(Path('work/2965_primitive_cubic_coefficient_ideal.json').read_text());assert len(functional['compressed_additional_rows'])==1;assert not(decode(functional['compressed_additional_rows'][0]['coefficient_ideal_generator'])-one);weights=[(tuple(functional['compact_coefficient_monomials'][i]),decode(q))for i,q in functional['compressed_additional_rows'][0]['factor_witness']];piv.append({'weights':weights});assert len(B)==len(piv)==16
for j,row in enumerate(B):assert not(evaluate(row,piv[j])-one)and all(not evaluate(row,p)for p in piv[:j])
print('GLOBAL_16_CUBIC_FUNCTIONAL_UNIT_BLOCK_PASS',time.monotonic()-start,flush=True)
F=[decode(p)for p in foundation['full_basis']];K0=foundation['summary']['source_common_eta_power'];assert K0==K;records=[]
def cube_reduce(r):
 out=[]
 for j,p in enumerate(piv):
  q=evaluate(r,p)
  if q:r=r-q*B[j];out.append([j,q.encode()])
 assert not r
 return out
for rec in foundation['summary']['necessary_equations']:
 poly=fmpq_mpoly(rec['divided_equation'],ctx)*g[11]**(rec['u11_valuation']-1);records.append({'source':rec['source'],'cube_decomposition':cube_reduce(Laurent(poly))})
print('ALL27_ORIGINAL_S_SYZYGY_CUBICS_IN_COMPRESSED16_PASS',time.monotonic()-start,flush=True)
missing=json.loads(Path('work/2956_complete_zero_Pf_source_span.json').read_text())['remaining4source_memberships'];extra=[]
for rec in missing:
 r=Laurent(full[rec['source']])
 for j,q in rec['reductions']:r=r-decode(q)*F[j]
 if r:
  assert all(m[11]>=1 for m in r.p.to_dict());rr=Laurent(r.p//g[11],r.x,r.e);extra.append({'source':rec['source'],'cube_decomposition':cube_reduce(rr)})
 else:extra.append({'source':rec['source'],'full_residual_zero':True})
print('ALL495_FULL_ORIGINAL_PF_SOURCE_BLOCK_COVER_PASS',time.monotonic()-start,flush=True)
seeds=[r*Laurent(ctx.constant(1),0,-K)for r in F];seedpiv=[tuple(m)for m in foundation['summary']['basis_pivots']]
for j,row in enumerate(seeds):
 restricted=Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e);assert not(restricted-decode(foundation['zero_basis'][j]))
for row,p in zip(B,piv):
 seeds.append(row*Laurent(g[11]))
 if isinstance(p,tuple):m=list(p);m[11]+=1;seedpiv.append(tuple(m))
 else:
  newweights=[]
  for m,q in p['weights']:mm=list(m);mm[11]+=1;newweights.append((tuple(mm),q))
  seedpiv.append({'weights':newweights})
assert len(seeds)==len(seedpiv)==480
report={'status':'PASS_GLOBAL_ORIGINAL_480_PFAFFIAN_ROW_MODULE_BLOCK_ON_XI_ETA_UNITS','scope':'Original495degree4Pfaffian coefficient row module overQQ[xi^+-1,eta^+-1], no P or u11 inverted. Candidate classification not asserted.','basis_count':480,'zero_restriction_basis_count':464,'compressed_cubic_image_basis_count':16,'pivot_block':'unit upper triangular, final cubic direction uses an explicitly verified coefficient functional','all27_cubic_image_decompositions':records,'remaining4_full_source_decompositions':extra,'source_module_DAG_sha256':hashlib.sha256(Path('work/2954_fast_laurent_unit_gaussian.json').read_bytes()).hexdigest(),'seconds':time.monotonic()-start};Path('work/2967_original_Pfaffian_block_seed.json').write_text(json.dumps(report,indent=2)+'\n')
with gzip.open('work/2967_original_Pfaffian_block_seed_cache.json.gz','wt',compresslevel=3)as stream:json.dump({'seeds':[p.encode()for p in seeds],'pivots':[encodepivot(p)for p in seedpiv],'cubic_rows':[p.encode()for p in B],'summary':report},stream)
print(report['status'],time.monotonic()-start,flush=True)
