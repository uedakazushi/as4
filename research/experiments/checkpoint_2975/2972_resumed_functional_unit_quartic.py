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
 number=bez_counter;bez_counter+=1;path=Path('work/2972_unit_ideal_'+str(number)+'.sing');source='ring R=0,(xi,eta,z),dp;short=0;ideal J='+','.join(ser(rec[3])for rec in coeffs)+',z*xi*eta-1;ideal G=std(J);if(ncols(G)==1 && G[1]==1){ideal H=1;matrix U=lift(J,H);poly check=0;int j;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=1){ERROR("Bad Bezout lift");}print("EXACT_FUNCTIONAL_UNIT_IDEAL_PASS");for(j=1;j<ncols(J);j++){if(U[j,1]!=0){printf("BEZ_COEF %s %s",j,string(U[j,1]));}}}else{print("PROPER_FUNCTIONAL_COEFFICIENT_IDEAL");}quit;\n';path.write_text(source)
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
source_hash=digest.hexdigest();Path('work/2972_source_description.json').write_text(json.dumps({'source_sha256':source_hash,'descriptors':descriptors,'compressed_cubic_rows':[p.encode()for p in cubic_rows],'scope':'All source rows are necessary on original xi*eta*u11 nonzero chart.'},indent=2)+'\n')
with gzip.open('work/2967_original_Pfaffian_block_seed_cache.json.gz','rt')as stream:seed_cache=json.load(stream)
assert seed_cache['summary']['status']=='PASS_GLOBAL_ORIGINAL_480_PFAFFIAN_ROW_MODULE_BLOCK_ON_XI_ETA_UNITS'
basis=[decode(p)for p in seed_cache['seeds']];pivots=[decpivot(p)for p in seed_cache['pivots']];assert len(basis)==len(pivots)==480;nodes=[]
for i in range(464):nodes.append({'origin':'verified_original_Pfaffian_block_seed','seed_index':i,'block_certificate':'work/2967_original_Pfaffian_block_seed.json','pivot':encpivot(pivots[i])})
for i in range(16):
 source_index=495+i*12+11;assert not(basis[464+i]-sources[source_index]);nodes.append({'origin':'source','source':source_index,'reductions':[],'unit_normalization':one.encode(),'pivot':encpivot(pivots[464+i])})
zero_relations=[];done=set(range(495))|{495+i*12+11 for i in range(16)};frequencies={}
print('GLOBAL_ORIGINAL_PF_UNIT_BLOCK_SEEDED',len(basis),len(done),time.monotonic()-start,flush=True)
for row in sources:
 for mon in set(m[:12]for m in row.p.to_dict()):frequencies[mon]=frequencies.get(mon,0)+1
cachepath=Path('work/2972_functional_quartic_cache.json.gz')
inputcache=cachepath if cachepath.exists()else Path('work/2968_functional_quartic_cache.json.gz')
resume_pending=None
if inputcache.exists():
 with gzip.open(inputcache,'rt')as stream:resume=json.load(stream)
 assert resume['source_sha256']==source_hash;basis=[decode(p)for p in resume['basis']];pivots=[decpivot(p)for p in resume['summary']['pivots']];nodes=resume['summary']['basis_DAG'];done=set(resume['summary']['done_sources']);zero_relations=resume['summary']['zero_row_relations'];resume_pending=resume.get('pending_states');print('RESUME_FUNCTIONAL_UNIT_QUARTIC',len(basis),len(done),flush=True)
pending=[{'source':i,'row':sources[i],'reductions':[],'last':0}for i in sorted(set(range(len(sources)))-done,key=lambda i:len(sources[i].p))];stage=time.monotonic()
if resume_pending is not None:pending=[{'source':v['source'],'row':decode(v['row']),'reductions':v['reductions'],'last':v['last']}for v in resume_pending]
def save():
 data={'status':'EXACT_LAURENT_UNIT_FUNCTIONAL_QUARTIC_MODULE_EXPLORATION','source_sha256':source_hash,'source_count':700,'basis_count':len(basis),'pivots':[encpivot(p)for p in pivots],'basis_DAG':nodes,'done_sources':sorted(done),'pending_sources':sorted(set(range(700))-done),'zero_row_relations':zero_relations,'seconds':time.monotonic()-stage};temporary=Path('work/2972_functional_quartic_module.json.tmp');temporary.write_text(json.dumps(data,indent=2)+'\n');temporary.replace('work/2972_functional_quartic_module.json');return data
def height(c):
 q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
def add(row,pivot,node):
 assert not(evaluate(row,pivot)-one);assert all(not evaluate(row,p)for p in pivots);basis.append(row);pivots.append(pivot);node['pivot']=encpivot(pivot);nodes.append(node)
for passno in range(100):
 before=len(basis);remaining=[]
 for position,rec in enumerate(pending):
  r=rec['row'];red=rec['reductions'];capped=False;next_index=rec['last']
  for j in range(rec['last'],len(basis)):
   c=evaluate(r,pivots[j])
   if time.monotonic()-stage>360 or(c and len(c.p)*len(basis[j].p)>1500000):capped=True;break
   if c:r=r-c*basis[j];red.append([j,c.encode()])
   next_index=j+1
   if not r:break
   if len(r.p)>100000:capped=True;break
  if not r:zero_relations.append({'source':rec['source'],'reductions':red});done.add(rec['source'])
  else:
   units=[]if capped else[(m,c)for m,c in r.groups().items()if c.unit()]
   if not units:rec.update(row=r,reductions=red,last=(next_index if capped else len(basis)));remaining.append(rec)
   else:
    m,c=min(units,key=lambda v:(height(v[1]),frequencies.get(v[0],9999),abs(v[1].x)+abs(v[1].e),v[0]));scale=c.inverse_unit();add(r*scale,m,{'origin':'source','source':rec['source'],'reductions':red,'unit_normalization':scale.encode()});done.add(rec['source'])
  if len(done)%25==0:print('FUNCTIONAL_UNIT_QUARTIC_PROGRESS',len(done),len(basis),len(remaining),time.monotonic()-stage,flush=True);save()
  if time.monotonic()-stage>360:remaining.extend(pending[position+1:]);break
 pending=remaining;save();print('FUNCTIONAL_UNIT_QUARTIC_PASS',passno+1,len(basis),len(pending),time.monotonic()-stage,flush=True)
 if not pending or time.monotonic()-stage>360:break
 if len(basis)==before:
  eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda r:len(r['row'].p));found=False
  for rec in eligible[:4]:
   f=functional_for(rec['row'])
   if f is None:continue
   pivot,proof=f;add(rec['row'],pivot,{'origin':'source','source':rec['source'],'reductions':rec['reductions'],'unit_normalization':one.encode(),'functional_Bezout_proof':proof});done.add(rec['source']);pending.remove(rec);found=True;print('VERIFIED_ROW_FUNCTIONAL_PIVOT_ADDED',len(basis),len(rec['row'].p),time.monotonic()-stage,flush=True);break
  if not found and len(eligible)>=2:
   first,second=eligible[:2];row=first['row']+second['row'];f=functional_for(row)
   if f is not None:
    pivot,proof=f;add(row,pivot,{'origin':'pair_source_sum','sources':[first['source'],second['source']],'reductions':first['reductions']+second['reductions'],'functional_Bezout_proof':proof});found=True;print('VERIFIED_PAIR_FUNCTIONAL_PIVOT_ADDED',len(basis),time.monotonic()-stage,flush=True)
  if not found:print('NO_UNIT_ROW_FUNCTIONAL_IN_BOUNDED_SEARCH',len(eligible),flush=True);break
summary=save()
cachetmp=Path(str(cachepath)+'.tmp')
with gzip.open(cachetmp,'wt',compresslevel=1)as stream:json.dump({'source_sha256':source_hash,'basis':[p.encode()for p in basis],'summary':summary,'pending_states':[{'source':v['source'],'row':v['row'].encode(),'reductions':v['reductions'],'last':v['last']}for v in pending]},stream)
cachetmp.replace(cachepath)
P=nn['SS'];ep=int(min(m[-1]for m in P.to_dict()));P=P//g[-1]**ep;rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());targets=[];residuals={};forms={}
def param(poly):return ctx.from_dict({(0,)*12+m:fmpq(str(c))for m,c in s.Poly(poly,xi,eta,domain=s.QQ).terms()})
for j in [1,2,3,4,5,6,7,8,10]:
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));L=g[j]-param(s.diff(expr,t))*g[9]-param(expr.subs(t,0))*g[11];r=Laurent(P*L);trace=[]
 for k,pivot in enumerate(pivots):
  c=evaluate(r,pivot)
  if c:r=r-c*basis[k];trace.append([k,c.encode()])
 forms[j]=L;residuals[j]=r;targets.append({'defect':j,'linear_form':str(L),'reduction':trace,'residual':r.encode(),'membership':not r});print('FUNCTIONAL_GLOBAL_P_LINEAR_TARGET',j,not r,len(r.p),time.monotonic()-stage,flush=True)
combos=[]
for a,b in [(4,1),(3,5),(6,5),(7,1),(10,1)]:
 r=residuals[a]-residuals[b];combos.append({'defects':[a,b],'linear_form':str(forms[a]-forms[b]),'membership':not r,'residual_terms':len(r.p)});print('FUNCTIONAL_GLOBAL_P_LINEAR_DIFFERENCE',a,b,not r,len(r.p),flush=True)
Path('work/2972_global_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_LAURENT_FUNCTIONAL_MODULE_TARGET_REDUCTIONS','scope':'Only zero residuals prove global original xi*eta*P*u11 unit linear necessities. Nonzero residuals inconclusive.','basis_count':len(basis),'source_span_complete':not summary['pending_sources'],'targets':targets,'differences':combos,'seconds':time.monotonic()-stage},indent=2)+'\n')
