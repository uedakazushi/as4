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
permanent=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.py').resolve();text=permanent.read_text();text=text[:text.index("\nwith gzip.open(ROOT/literal['witness_stream'],'rt')as stream:")];fresh={'__file__':str(permanent),'__name__':'independent_original_kernel_replay'};exec(compile(text,str(permanent),'exec'),fresh);assert N.shape==fresh['N'].shape and all(s.cancel(a-b)==0 for a,b in zip(N,fresh['N']));assert K==fresh['K'];print('FRESH_ORIGINAL_FULL_KERNEL_MATCH_PASS',time.monotonic()-start,flush=True)
with gzip.open('work/2954_fast_laurent_unit_basis_cache.json.gz','rt')as stream:cache=json.load(stream)
parent=cache['summary'];assert parent['source_common_eta_power']==K;R=[];F=[];piv=[tuple(m)for m in parent['basis_pivots']]
def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
for j,node in enumerate(parent['basis_DAG']):
 r=Laurent(zero[node['source']]);f=Laurent(full[node['source']])
 for k,q in node['reductions']:
  assert 0<=k<j;q=decode(q);assert all(not any(m[:12])for m in q.p.to_dict());r=r-q*R[k];f=f-q*F[k]
 u=decode(node['unit_normalization']);assert u.unit();r=r*u;f=f*u;binary=[r.coefficient(m)for m in piv[:j+1]];reference=r.groups();assert all(not(value-reference.get(m,zerolp))for m,value in zip(piv[:j+1],binary));assert not(reference[piv[j]]-one);assert all(not reference.get(m,zerolp)for m in piv[:j]);assert not(r-decode(cache['zero_basis'][j]));assert not(f-decode(cache['full_basis'][j]));R.append(r);F.append(f)
 if j%50==0:print('ORIGINAL_LAURENT_UNIT_DAG_AND_PIVOT_UNIT_TRIANGULAR_PASS',j,time.monotonic()-start,flush=True)
for eq in parent['necessary_equations']:
 r=Laurent(zero[eq['source']]);f=Laurent(full[eq['source']])
 for k,q in eq['reductions']:q=decode(q);r=r-q*R[k];f=f-q*F[k]
 assert not r;q=fmpq_mpoly(eq['divided_equation'],ctx);assert not(f-Laurent(fmpq(eq['rational_leading_coefficient'])*g[11]**eq['u11_valuation']*q,eq['full_lift_xi_shift'],eq['full_lift_eta_shift']))
Path('work/2955_full_original_unit_basis_replay.json').write_text(json.dumps({'status':'PASS_FRESH_ORIGINAL_KERNEL_AND_PARTIAL_LAURENT_UNIT_GAUSSIAN_DAG','basis_rows':len(R),'necessary_equations':len(parent['necessary_equations']),'pivot_submatrix_is_unit_upper_triangular':True,'all_previous_pivots_zero':True,'scope':'Exact original zero-restriction Pfaffian row module on xi*eta nonzero; candidate classification NOT asserted.','seconds':time.monotonic()-start},indent=2)+'\n');print('FRESH_ORIGINAL_LAURENT_UNIT_REPLAY_PASS',len(R),len(parent['necessary_equations']),time.monotonic()-start,flush=True)
