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
import gzip,hashlib,os,subprocess,itertools
from flint import fmpq_mpoly_ctx
pc3=fmpq_mpoly_ctx.get(('xi','eta','z'),ordering='lex');cas_env=os.environ.copy();cas_env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';cas_env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';bez_counter=0

def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
def encpivot(p):
 if isinstance(p,tuple):return {'kind':'coordinate','monomial':[int(v)for v in p]}
 return {'kind':'functional','weights':[[[int(v)for v in m],q.encode()]for m,q in p['weights']]}
def decpivot(p):return tuple(p['monomial'])if p['kind']=='coordinate'else{'weights':[(tuple(m),decode(q))for m,q in p['weights']]}
def evaluate(row,pivot):
 if isinstance(pivot,tuple):return row.coefficient(pivot)
 return sum((q*row.coefficient(m)for m,q in pivot['weights']),zerolp)
def ideal_unit_weights(coefficients):
 global bez_counter
 for i,c in enumerate(coefficients):
  if c.unit():return [(i,c.inverse_unit())],{'kind':'existing_monomial_unit'}
 coeffs=[];seen=set();gg=None
 for i,c in enumerate(coefficients):
  if not c:continue
  assert all(not any(m[:12])for m in c.p.to_dict());lc=c.p.leading_coefficient();p=c.p/lc
  if str(p)in seen:continue
  seen.add(str(p));coeffs.append((i,c,lc,p));gg=p if gg is None else gg.gcd(p)
 if gg is None or gg.total_degree()>0:return None
 def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
 number=bez_counter;bez_counter+=1;path=Path('work/2979_unit_ideal_'+str(number)+'.sing');source='ring R=0,(xi,eta,z),dp;short=0;ideal J='+','.join(ser(rec[3])for rec in coeffs)+',z*xi*eta-1;ideal G=std(J);if(ncols(G)==1 && G[1]==1){ideal H=1;matrix U=lift(J,H);poly check=0;int j;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=1){ERROR("Bad Bezout lift");}print("EXACT_FUNCTIONAL_UNIT_IDEAL_PASS");for(j=1;j<ncols(J);j++){if(U[j,1]!=0){printf("BEZ_COEF %s %s",j,string(U[j,1]));}}}else{print("PROPER_FUNCTIONAL_COEFFICIENT_IDEAL");}quit;\n';path.write_text(source)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=cas_env,text=True,capture_output=True,timeout=10)
 except subprocess.TimeoutExpired:print('FUNCTIONAL_UNIT_IDEAL_TIMEOUT',number,flush=True);return None
 valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'EXACT_FUNCTIONAL_UNIT_IDEAL_PASS'in rr.stdout.splitlines();print('FUNCTIONAL_UNIT_IDEAL_RESULT',number,len(coeffs),unit,time.monotonic()-start,flush=True)
 if not unit:return None
 weights=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('BEZ_COEF '):continue
  _,j,p=line.split(' ',2);i,c,lc,_=coeffs[int(j)-1];q=zerolp
  for m,co in fmpq_mpoly(p,pc3).to_dict().items():q=q+Laurent(ctx.constant(co),int(m[0]-m[2]),int(m[1]-m[2]))
  weights.append((i,q*Laurent(ctx.constant(1/lc),-c.x,-c.e)))
 answer=sum((q*coefficients[i]for i,q in weights),zerolp);assert not(answer-one)
 return weights,{'kind':'verified_parameter_Bezout','source_file':str(path),'source':source,'output':rr.stdout}

_full_ideal_unit_weights=ideal_unit_weights
from flint import nmod_mat,fmpq_mat
def _constant_parameter_unit_weights(coefficients):
 items=[];seen=set()
 for index,c in enumerate(coefficients):
  if not c:continue
  lc=c.p.leading_coefficient();p=c.p/lc
  if str(p)in seen:continue
  seen.add(str(p));items.append((index,c,lc,p))
 if not items:return None
 dicts=[r[3].to_dict()for r in items];mons=sorted(set(m for dd in dicts for m in dd));where={m:i for i,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),len(items),prime);inverses={}
 for j,dd in enumerate(dicts):
  for m,c in dd.items():
   den=int(c.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   A[where[m],j]=int(c.numerator)*inverses[den]%prime
 RR,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not RR[i,j]:j+=1
  pc.append(j);j+=1
 del RR
 if not rank or rank>160:return None
 TT,r2=A.transpose().rref();assert rank==r2;pr=[];j=0
 for i in range(rank):
  while not TT[i,j]:j+=1
  pr.append(j);j+=1
 del A,TT
 candidates=sorted(pr,key=lambda k:(sum(mons[k][-2:]),mons[k]))[:8];zero=fmpq(0);AA=fmpq_mat([[dicts[j].get(mons[i],zero)for j in pc]for i in pr]);BB=fmpq_mat([[1 if i==c else 0 for c in candidates]for i in pr]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB
 for k,target in enumerate(candidates):
  answer=sum((X[h,k]*items[j][3]for h,j in enumerate(pc)if X[h,k]),ctx.constant(0));unit=ctx.from_dict({mons[target]:fmpq(1)})
  if answer!=unit:continue
  a,b=int(mons[target][-2]),int(mons[target][-1]);weights=[]
  for h,j in enumerate(pc):
   if not X[h,k]:continue
   index,c,lc,p=items[j];weights.append((index,Laurent(ctx.constant(X[h,k]/lc),-a-c.x,-b-c.e)))
  assert not(sum((q*coefficients[i]for i,q in weights),zerolp)-one);print('CONSTANT_QQ_PARAMETER_UNIT_FUNCTIONAL_FOUND',rank,len(items),len(weights),a,b,time.monotonic()-start,flush=True);return weights,{'kind':'exact_QQ_constant_parameter_coefficient_combination','target_unit_monomial':[a,b],'weights_count':len(weights)}
 return None
def ideal_unit_weights(coefficients):
 result=_constant_parameter_unit_weights(coefficients)
 if result is not None:return result
 limits=sorted(set(min(len(coefficients),n)for n in [4,8,16,len(coefficients)]))
 for limit in limits:
  result=_full_ideal_unit_weights(coefficients[:limit])
  if result is not None:return result
 return None

def functional_for(row):
 items=sorted(row.groups().items(),key=lambda v:(v[1].p.total_degree(),len(v[1].p),v[0]));proof=ideal_unit_weights([c for m,c in items])
 if proof is None:return None
 weights,certificate=proof;pivot={'weights':[(items[i][0],q)for i,q in weights]};assert not(evaluate(row,pivot)-one);return pivot,certificate

with gzip.open('work/2960_cubic_cache.json.gz','rt')as stream:old_cubics=json.load(stream)
cubic_rows=[decode(p)for p in old_cubics['basis']];primitive=json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text());compressed=json.loads(Path('work/2963_compress_cubic_coefficient_ideal.json').read_text());assert compressed['status']=='PASS_EXACT_QQ_CUBIC_REMAINDER_COEFFICIENT_IDEAL_COMPRESSION';assert len(compressed['compressed_additional_rows'])==1 and decode(compressed['compressed_additional_rows'][0]['coefficient_ideal_generator']).unit();cubic_rows.append(decode(primitive['primitive_row']));assert len(cubic_rows)==16
sources=[];descriptors=[]
for i,p in enumerate(raw):
 ep=int(min(m[-1]for m in p.to_dict()));sources.append(Laurent(p//g[-1]**ep));descriptors.append(['original_Pf',i,ep])
for i,p in enumerate(cubic_rows):
 for j in range(12):sources.append(p*Laurent(g[j]));descriptors.append(['proved_compressed_cubic_row',i,j])
extra=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text())
for rec in selection['selected']:
 i=rec['equation_index'];sources.append(Laurent(fmpq_mpoly(extra['nonzero_chart_equations'][i]['divided_equation'],ctx)));descriptors.append(['proved_extra_quartic',i])
assert len(sources)==700;digest=hashlib.sha256()
for p in sources:digest.update(json.dumps(p.encode(),sort_keys=True).encode())
source_hash=digest.hexdigest();Path('work/2979_source_description.json').write_text(json.dumps({'source_sha256':source_hash,'descriptors':descriptors,'compressed_cubic_rows':[p.encode()for p in cubic_rows],'scope':'All source rows are necessary on original xi*eta*u11 nonzero chart.'},indent=2)+'\n')
import pickle
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location('native_binary','work/2977_native_polynomial_binary.py');codec=module_from_spec(spec);spec.loader.exec_module(codec)
latest=json.loads(Path('work/2972_functional_quartic_module.json').read_text());basis=[]
with gzip.open('work/2978_native_basis602.binary.gz','rb')as stream:
 header=pickle.load(stream);assert header['source_sha256']==source_hash==latest['source_sha256']
 for i in range(header['basis_count']):
  record,x,e=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(record,ctx),x,e))
 footer=pickle.load(stream);assert footer['completed_basis_records']==len(basis)==602 and footer['all_polynomial_roundtrips_exact']
old=header['summary'];assert latest['basis_DAG'][:602]==old['basis_DAG'];assert latest['pivots'][:602]==old['pivots'];pivots=[decpivot(p)for p in latest['pivots']];print('VERIFIED_BINARY602_BASIS_LOADED',time.monotonic()-start,flush=True)
for j,node in enumerate(latest['basis_DAG'][602:],start=602):
 origin=node['origin']
 if origin=='source':r=sources[node['source']]
 elif origin=='pair_source_sum':r=sum((sources[i]for i in node['sources']),zerolp)
 else:raise ValueError(origin)
 for k,record in node['reductions']:
  assert 0<=k<j;q=decode(record);assert all(not any(m[:12])for m in q.p.to_dict());r=r-q*basis[k]
 scale=decode(node['unit_normalization'])if 'unit_normalization'in node else one;assert scale.unit();r=r*scale;assert not(evaluate(r,pivots[j])-one);assert all(not evaluate(r,p)for p in pivots[:j]);basis.append(r);print('EXACT_ADDITIONAL_UNIT_ROW_DAG_REPLAY_PASS',j,len(r.p),time.monotonic()-start,flush=True)
assert len(basis)==latest['basis_count']==609
output=Path('work/2979_native_basis609.binary.gz');temporary=Path(str(output)+'.tmp');header={'format':'AS4_NATIVE_INTEGER_POLYNOMIAL_CACHE_V1','source_sha256':source_hash,'basis_count':len(basis),'summary':latest,'pending_count':0,'replayed_new_rows':7}
with gzip.open(temporary,'wb',compresslevel=1)as stream:
 pickle.dump(header,stream,protocol=5);terms=0
 for i,row in enumerate(basis):
  codec.dump_element(stream,row,verify=True,context=ctx);terms+=len(row.p)
  if i%50==0:print('REPLAY609_STREAMED_BINARY_EXACT_ROUNDTRIP',i,terms,time.monotonic()-start,flush=True);stream.flush()
 pickle.dump({'completed_basis_records':len(basis),'all_polynomial_roundtrips_exact':True,'total_terms':terms},stream,protocol=5)
temporary.replace(output);report={'status':'PASS_RECOVERED609_NATIVE_ROWS_AND_ALL_BINARY_ROUNDTRIPS','basis_count':609,'new_rows_independently_replayed':7,'pending_sources':len(latest['pending_sources']),'source_sha256':source_hash,'binary_bytes':output.stat().st_size,'seconds':time.monotonic()-start};Path('work/2979_replay609_binary_cache.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
