from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zero=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zero.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);full=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)]
localization_factors=(g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1)
class Laurent:
 __slots__=('p','x','e','loc','cache','unit_data')
 def __init__(self,p,x=0,e=0,loc=(0,0,0)):
  self.cache=None;self.unit_data=None;loc=list(loc)
  if not p:self.p=p;self.x=self.e=0;self.loc=(0,0,0);return
  mon=p.term_content().monoms()[0];a,b=int(mon[-2]),int(mon[-1]);p=p if not(a or b)else p//(g[-2]**a*g[-1]**b)
  for k,F in enumerate(localization_factors):
   if loc[k]>0:p=p*F**loc[k];loc[k]=0
   while loc[k]<0:
    q,r=divmod(p,F)
    if r:break
    p=q;loc[k]+=1
  self.p=p;self.x=int(x+a);self.e=int(e+b);self.loc=tuple(loc)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return Laurent(-self.p,self.x,self.e,self.loc)
 def __add__(self,o):
  if not self:return o
  if not o:return self
  x=min(self.x,o.x);e=min(self.e,o.e);loc=tuple(min(a,b)for a,b in zip(self.loc,o.loc));p=self.p*g[-2]**(self.x-x)*g[-1]**(self.e-e);q=o.p*g[-2]**(o.x-x)*g[-1]**(o.e-e)
  for k,F in enumerate(localization_factors):p=p*F**(self.loc[k]-loc[k]);q=q*F**(o.loc[k]-loc[k])
  return Laurent(p+q,x,e,loc)
 def __sub__(self,o):return self+-o
 def __mul__(self,o):return Laurent(self.p*o.p,self.x+o.x,self.e+o.e,tuple(a+b for a,b in zip(self.loc,o.loc)))
 def groups(self):
  if self.cache is None:
   d={}
   for m,c in self.p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
   self.cache={m:Laurent(ctx.from_dict(v),self.x,self.e,self.loc)for m,v in d.items()}
  return self.cache
 def coefficient(self,m):
  if self.cache is not None:return self.cache.get(m,zerolp)
  low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2
   if self.p.monomial(middle)[:12]>m:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   mon=self.p.monomial(low)
   if mon[:12]!=m:break
   dd[(0,)*12+mon[-2:]]=self.p.coefficient(low);low+=1
  return Laurent(ctx.from_dict(dd),self.x,self.e,self.loc)if dd else zerolp
 def unit(self):
  if self.unit_data is not None:return self.unit_data is not False
  if not self.p or any(any(m[:12])for m in self.p.monoms()):self.unit_data=False;return False
  q=self.p;powers=[0,0,0]
  for k,F in enumerate(localization_factors):
   while q.total_degree()>0:
    qq,r=divmod(q,F)
    if r:break
    q=qq;powers[k]+=1
  if q.total_degree()!=0:self.unit_data=False;return False
  self.unit_data=(q.leading_coefficient(),powers);return True
 def inverse_unit(self):
  assert self.unit();co,powers=self.unit_data
  return Laurent(ctx.constant(1/co),-self.x,-self.e,tuple(-a-b for a,b in zip(self.loc,powers)))
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e,'localized_parameter_shifts':list(self.loc)}
zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))
import gzip,hashlib,os,subprocess,itertools
from flint import fmpq_mpoly_ctx
pc3=fmpq_mpoly_ctx.get(('xi','eta','z'),ordering='lex');cas_env=os.environ.copy();cas_env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';cas_env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';bez_counter=0

def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'],tuple(v.get('localized_parameter_shifts',(0,0,0))))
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
 number=bez_counter;bez_counter+=1;path=Path('work/2981_unit_ideal_'+str(number)+'.sing');source='ring R=0,(xi,eta,z),dp;short=0;ideal J='+','.join(ser(rec[3])for rec in coeffs)+',z*xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1)-1;ideal G=std(J);if(ncols(G)==1 && G[1]==1){ideal H=1;matrix U=lift(J,H);poly check=0;int j;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=1){ERROR("Bad Bezout lift");}print("EXACT_FUNCTIONAL_UNIT_IDEAL_PASS");for(j=1;j<ncols(J);j++){if(U[j,1]!=0){printf("BEZ_COEF %s %s",j,string(U[j,1]));}}}else{print("PROPER_FUNCTIONAL_COEFFICIENT_IDEAL");}quit;\n';path.write_text(source)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=cas_env,text=True,capture_output=True,timeout=10)
 except subprocess.TimeoutExpired:print('FUNCTIONAL_UNIT_IDEAL_TIMEOUT',number,flush=True);return None
 valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'EXACT_FUNCTIONAL_UNIT_IDEAL_PASS'in rr.stdout.splitlines();print('FUNCTIONAL_UNIT_IDEAL_RESULT',number,len(coeffs),unit,time.monotonic()-start,flush=True)
 if not unit:return None
 weights=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('BEZ_COEF '):continue
  _,j,p=line.split(' ',2);i,c,lc,_=coeffs[int(j)-1];q=zerolp
  for m,co in fmpq_mpoly(p,pc3).to_dict().items():q=q+Laurent(ctx.constant(co),int(m[0]-m[2]),int(m[1]-m[2]),(-int(m[2]),)*3)
  weights.append((i,q*Laurent(ctx.constant(1/lc),-c.x,-c.e,tuple(-v for v in c.loc))))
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
   index,c,lc,p=items[j];weights.append((index,Laurent(ctx.constant(X[h,k]/lc),-a-c.x,-b-c.e,tuple(-v for v in c.loc))))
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

import pickle,copy
sys.path.insert(0,'work')
from importlib import import_module
codec=import_module('2977_native_polynomial_binary')
_functional_original=functional_for
def functional_for(row):
 coeffs=list(row.groups().values());common=None
 for c in coeffs:
  common=c.p if common is None else common.gcd(c.p)
  if common.total_degree()==0:break
 if common is not None:
  for F in localization_factors:
   while common.total_degree()>0:
    qq,rr=divmod(common,F)
    if rr:break
    common=qq
 if common is None or common.total_degree()>0:return None
 return _functional_original(row)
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
with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:
 original_header=pickle.load(stream);seedfull=[]
 for i in range(464):
  rec,x,e=pickle.load(stream);seedfull.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
with gzip.open('work/2994_iterated_cubic.binary.gz','rb')as stream:
 old=pickle.load(stream);cubics=[]
 for node in old['cubic_DAG']:
  rec,x,e,loc=pickle.load(stream);cubics.append((node,Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc)))
 qb=[];qf=[]
 for i in range(old['zero_basis_count']):
  rec,x,e,loc=pickle.load(stream);qb.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc));rec,x,e,loc=pickle.load(stream);qf.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
 assert not old['pending_sources'];footer=pickle.load(stream);assert footer['roundtrips_exact']
def restriction(row):return Laurent(ctx.from_dict({m:c for m,c in row.p.to_dict().items()if m[11]==0}),row.x,row.e,row.loc)
basis=[restriction(row)for row in seedfull]+qb;companions=seedfull+qf;pivots=[decpivot(v)for v in original_header['summary']['pivots'][:464]]+[decpivot(n['pivot'])for n in old['zero_basis_DAG']]
nodes=[{'origin':'verified_original_zero_block_seed','seed_index':i,'pivot':encpivot(pivots[i])}for i in range(464)]+[{'origin':'verified_localized_zero_block_seed','seed_index':i,'pivot':encpivot(pivots[464+i]),'source_file':'work/2994_iterated_cubic_extraction.json'}for i in range(len(qb))]
header={'source_sha256':original_header['source_sha256']};done=set(original_header['summary']['done_sources']);pending=[{'source':i,'row':restriction(sources[i]),'full':sources[i],'reductions':[],'last':0}for i in sorted(set(range(700))-done,key=lambda i:len(sources[i].p))];stage=time.monotonic();print('FULL700_ZERO_MODULE_RESUME',len(basis),len(cubics),len(pending),time.monotonic()-start,flush=True)
def save():
 out={'status':'EXACT_QQ_LOCALIZED_DLC_ITERATED_S_COLON_EXPLORATION','only_additional_parameter_units':['xi^2-4*eta','eta-xi+1','9*eta-2*xi^2-xi+1'],'source_binary':'full700_original_sources_plus_2994_localized_zero_block','source_sha256':header['source_sha256'],'source_count':43,'zero_basis_count':len(basis),'new_cubic_count':len(cubics),'zero_basis_DAG':nodes,'cubic_DAG':[v[0]for v in cubics],'pending_sources':[r['source']for r in pending],'seconds':time.monotonic()-stage}
 Path('work/2995_iterated_cubic_extraction.json').write_text(json.dumps(out,indent=2)+'\n');return out

def add(row,full,pivot,node):
 assert not(evaluate(row,pivot)-one);assert all(not evaluate(row,p)for p in pivots);assert not(restriction(full)-row)
 basis.append(row);companions.append(full);pivots.append(pivot);node['pivot']=encpivot(pivot);nodes.append(copy.deepcopy(node))

for passno in range(60):
 before=len(basis);remaining=[]
 for position,rec in enumerate(pending):
  row,full=rec['row'],rec['full'];red=rec['reductions'];last=rec['last'];capped=False
  for j in range(last,len(basis)):
   co=evaluate(row,pivots[j])
   if time.monotonic()-stage>150 or(co and len(co.p)*len(companions[j].p)>2_000_000):capped=True;break
   if co:row=row-co*basis[j];full=full-co*companions[j];red.append([j,co.encode()])
   last=j+1
   if not row:break
  if not row:
   assert not restriction(full)
   if full:
    assert all(m[11]>0 for m in full.p.monoms());cubic=Laurent(full.p//g[11],full.x,full.e,full.loc)
    cubics.append(({'source':rec['source'],'reductions':copy.deepcopy(red)},cubic));print('NEW_EXACT_S_DIVIDED_CUBIC',len(cubics),len(cubic.p),time.monotonic()-stage,flush=True)
  else:
   units=[]if capped else[(m,c)for m,c in row.groups().items()if c.unit()]
   if units:
    mon,co=min(units,key=lambda v:(len(v[1].p),abs(v[1].x)+abs(v[1].e),v[0]));scale=co.inverse_unit();add(row*scale,full*scale,mon,{'origin':'source','source':rec['source'],'reductions':red,'normalization':scale.encode()})
   else:rec.update(row=row,full=full,reductions=red,last=last);remaining.append(rec)
  if time.monotonic()-stage>150:remaining.extend(pending[position+1:]);break
 pending=remaining;save();print('ZERO_RESTRICTION_PASS',passno+1,len(basis),len(cubics),len(pending),time.monotonic()-stage,flush=True)
 if not pending or time.monotonic()-stage>150:break
 if len(basis)==before:
  found=False
  for rec in sorted((r for r in pending if r['last']==len(basis)),key=lambda v:len(v['row'].p))[:12]:
   f=functional_for(rec['row'])
   if f is None:continue
   pivot,proof=f;add(rec['row'],rec['full'],pivot,{'origin':'source','source':rec['source'],'reductions':rec['reductions'],'normalization':one.encode(),'functional_proof':proof});pending.remove(rec);found=True;print('ZERO_RESTRICTION_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:
   eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda v:len(v['row'].p))
   for aa,bb in itertools.combinations(eligible[:10],2):
    row=aa['row']+bb['row'];f=functional_for(row)
    if f is None:continue
    pivot,proof=f;add(row,aa['full']+bb['full'],pivot,{'origin':'pair_source_sum','sources':[aa['source'],bb['source']],'reductions':aa['reductions']+bb['reductions'],'normalization':one.encode(),'functional_proof':proof});found=True;print('ZERO_RESTRICTION_PAIR_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:print('BOUNDED_FUNCTIONAL_SEARCH_INCONCLUSIVE',flush=True);break
def dump_localized(stream,row,verify=True,context=None):
 packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5)
summary=save()
cache=Path('work/2995_iterated_cubic.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as stream:
 pickle.dump(summary,stream,protocol=5)
 for trace,cubic in cubics:dump_localized(stream,cubic,verify=True,context=ctx)
 for z,f in zip(basis,companions):dump_localized(stream,z,verify=True,context=ctx);dump_localized(stream,f,verify=True,context=ctx)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k not in ('row','full')},stream,protocol=5);dump_localized(stream,rec['row'],verify=True,context=ctx);dump_localized(stream,rec['full'],verify=True,context=ctx)
 pickle.dump({'roundtrips_exact':True,'cubic_count':len(cubics),'zero_basis_count':len(basis),'pending_count':len(pending)},stream,protocol=5)
tmp.replace(cache)
print('EXACT_CUBIC_EXTRACTION_CACHE_SAVED',len(cubics),len(basis),len(pending),time.monotonic()-stage,flush=True)
