"""Primitive fractionfree Buchberger over QQ(k,tau), degree <=4, resumable."""
from pathlib import Path
from functools import lru_cache
import json,time,math,itertools,hashlib,heapq,sys
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();limit=float(sys.argv[1])if len(sys.argv)>1 else 60.;pc=fmpz_mpoly_ctx.get(('k','tau'));qc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));ZERO=pc.constant(0);ONE=pc.constant(1);BOUND=int(sys.argv[2]);assert BOUND in[3,4];candidate_path=Path('work/6051_compact_GB_candidate_degree'+str(BOUND)+'.json');candidate=json.load(open(candidate_path));priority=candidate['variable_priority'];PROPOSAL=candidate['generators'];source=[];source_hash=hashlib.sha256(json.dumps([priority,PROPOSAL]).encode()).hexdigest();statepath=Path('work/6052_native_compact_GB_degree'+str(BOUND)+'_state.json')
@lru_cache(None)
def key(m):return(sum(m),tuple(-m[j]for j in reversed(priority)))
ALLMON={d:sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),d)},key=key,reverse=True)for d in[2,3,4]}
def divides(a,b):return all(x<=y for x,y in zip(a,b))
def subex(a,b):return tuple(x-y for x,y in zip(a,b))
def addex(a,b):return tuple(x+y for x,y in zip(a,b))
def primitive(f):
 f={m:p for m,p in f.items()if p}
 if not f:return f
 g=min(f.values(),key=len)
 for p in f.values():
  if g==ONE or g==-ONE:break
  g=g.gcd(p)
 if g!=ONE:f={m:p//g for m,p in f.items()}
 return f

def parse(text):
 p=fmpq_mpoly(text,qc);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));f={}
 for ex,c in p.to_dict().items():
  m=tuple(map(int,ex[:9]));e=tuple(map(int,ex[9:]));f[m]=f.get(m,ZERO)+pc.from_dict({e:int(c*D)})
 return primitive(f)
def encode(f):return[[list(m),str(p)]for m,p in sorted(f.items(),key=lambda t:key(t[0]),reverse=True)]
def decode(f):return{tuple(m):fmpz_mpoly(p,pc)for m,p in f}
G=[];LM=[];RED={};pairs=[];stats={'reductions':0,'pairs_processed':0,'product_criterion_skips':0};phase='source';source_index=0;current_pair=None;current_f=None;verify_index=0;INHERITED=None
class Pause(Exception):
 def __init__(self,f,reason):self.poly=f;self.reason=reason

def add_reducers(index):
 lm=LM[index]
 for d,mons in ALLMON.items():
  if d<sum(lm):continue
  for m in mons:
   if m not in RED and divides(lm,m):RED[m]=(index,subex(m,lm))

def add_poly(f):
 f=primitive(f);assert f;degrees={sum(m)for m in f};assert len(degrees)==1 and next(iter(degrees))<=4;lm=max(f,key=key);idx=len(G);G.append(f);LM.append(lm);add_reducers(idx)
 for j in range(idx):
  lc=tuple(max(x,y)for x,y in zip(lm,LM[j]));degree=sum(lc)
  if degree>4:continue
  if all(min(x,y)==0 for x,y in zip(lm,LM[j])):stats['product_criterion_skips']+=1;continue
  heapq.heappush(pairs,(degree,j,idx))
 print('NATIVE_Q_GB_NEW_GENERATOR',idx,'degree',sum(lm),'wterms',len(f),'parameterterms',sum(len(p)for p in f.values()),'parameterdegrees',[max(int(p.degrees()[i])for p in f.values())for i in range(2)],'seconds',time.monotonic()-start,flush=True)

def spair(i,j):
 a,b=G[i],G[j];ma,mb=LM[i],LM[j];lc=tuple(max(x,y)for x,y in zip(ma,mb));sa,sb=subex(lc,ma),subex(lc,mb);ca,cb=a[ma],b[mb];gg=ca.gcd(cb);ca,cb=ca//gg,cb//gg;f={addex(m,sa):p*cb for m,p in a.items()}
 for m,p in b.items():mm=addex(m,sb);f[mm]=f.get(mm,ZERO)-p*ca
 return primitive(f)

def reduce_poly(f):
 while f:
  if time.monotonic()-start>limit:raise Pause(f,'TIMEGUARD')
  if sum(len(p)for p in f.values())>500000:raise Pause(f,'PARAMETER_TERM_SIZEGUARD')
  reducible=[m for m in f if m in RED]
  if not reducible:return primitive(f)
  m=max(reducible,key=key);j,shift=RED[m];a=f[m];b=G[j][LM[j]];g=a.gcd(b);a,b=a//g,b//g
  if b!=ONE:f={mm:p*b for mm,p in f.items()}
  for mm,p in G[j].items():
   at=addex(mm,shift);f[at]=f.get(at,ZERO)-a*p
   if not f[at]:del f[at]
  f=primitive(f);stats['reductions']+=1
  if stats['reductions']%200==0:print('NATIVE_Q_GB_REDUCTION_PROGRESS',stats['reductions'],'G',len(G),'remaining_pairs',len(pairs),'phase',phase,'seconds',time.monotonic()-start,flush=True)
 return f

def save(status,extra=None):
 report={'status':status,'source_sha256':source_hash,'phase':phase,'source_index':source_index,'verify_index':verify_index,'current_pair':current_pair,'current_polynomial':encode(current_f)if current_f is not None else None,'generator_source':str(candidate_path),'generator_count':len(G),'pairs':pairs,'stats':stats,'seconds_this_run':time.monotonic()-start,'inherited_degree3_parent':INHERITED}
 if extra:report.update(extra)
 tmp=statepath.with_suffix('.tmp');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(statepath);return report
if statepath.exists():
 s=json.load(open(statepath));assert s['source_sha256']==source_hash;phase=s['phase'];source_index=s['source_index'];verify_index=s.get('verify_index',0);current_pair=s['current_pair'];current_f=decode(s['current_polynomial'])if s['current_polynomial']is not None else None;G=[decode(f)for f in PROPOSAL];LM=[max(f,key=key)for f in G];pairs=[tuple(p)for p in s['pairs']];heapq.heapify(pairs);stats=s['stats'];INHERITED=s.get('inherited_degree3_parent')
 for j in range(len(G)):add_reducers(j)
 print('NATIVE_Q_GB_RESUME','phase',phase,'G',len(G),'pairs',len(pairs),'sourceindex',source_index,flush=True)
else:
 G=[decode(f)for f in PROPOSAL];LM=[max(f,key=key)for f in G];phase='validate';source_index=len(G)
 for f in G:assert len({sum(m)for m in f})==1 and sum(max(f,key=key))<=BOUND
 for j in range(len(G)):add_reducers(j)
 if BOUND==4:
  parentpath=Path('work/6052_native_compact_GB_degree3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_TRUNCATED_BUCHBERGER_AND_ORIGINAL_Q_INCLUSION' and parent['standard_degree_bound_count']==48 and parent['generator_count']==37
  assert hashlib.sha256(json.dumps([priority,PROPOSAL[:37]]).encode()).hexdigest()==parent['source_sha256']
  def check_list(count,bound):
   out=[('original',j)for j in range(15)]
   for i in range(count):
    for j in range(i):
     if sum(max(x,y)for x,y in zip(LM[i],LM[j]))<=bound and not all(min(x,y)==0 for x,y in zip(LM[i],LM[j])):out.append(('pair',j,i))
   return out
  oldchecks=check_list(37,3);newchecks=check_list(len(G),4);assert len(oldchecks)==parent['all_final_native_checks'] and newchecks[:len(oldchecks)]==oldchecks;verify_index=len(oldchecks)
  INHERITED={'state_sha256':hashlib.sha256(parentpath.read_bytes()).hexdigest(),'generator_source_sha256':parent['source_sha256'],'verified_check_count':verify_index,'reason':'Identicalfirst37generatorsandpriority; degree4checklistprefixequalsall65completeddegree3checks. Quarticgeneratorscannotalterdegree<=3reductions.'}
  print('INHERITED_NATIVE_DEGREE3_CHECKS',verify_index,flush=True)
 save('COMPACT_GB_PROPOSAL_IMPORTED_NATIVE_GATES_PENDING')
 print('COMPACT_GB_NATIVE_VALIDATION_STARTED','bound',BOUND,'G',len(G),flush=True)

try:
 while phase=='source':
  if source_index==len(source):phase='pairs';save('IN_PROGRESS_SOURCE_GENERATORS_INSERTED');break
  f=current_f if current_f is not None else parse(source[source_index]);f=reduce_poly(f)
  if f:add_poly(f)
  current_f=None;source_index+=1;save('IN_PROGRESS_INSERTING_SOURCE_GENERATORS')
 while phase=='pairs':
  if current_f is None:
   if not pairs:phase='validate';current_pair=None;save('CONSTRUCTION_COMPLETE_NATIVE_VALIDATION_PENDING');break
   degree,i,j=heapq.heappop(pairs);current_pair=[i,j];f=spair(i,j)
  else:f=current_f
  f=reduce_poly(f)
  if f:add_poly(f)
  current_f=None;current_pair=None;stats['pairs_processed']+=1
  if f or stats['pairs_processed']%20==0:save('IN_PROGRESS_BUCHBERGER_PAIRS')
 if phase=='validate':
  originals=json.load(open('work/5889_double_surface_conditional_model.json'))['quadrics'];checks=[('original',j)for j in range(15)]
  for i in range(len(G)):
   for j in range(i):
    if sum(tuple(max(x,y)for x,y in zip(LM[i],LM[j])))<=BOUND and not all(min(x,y)==0 for x,y in zip(LM[i],LM[j])):checks.append(('pair',j,i))
  while verify_index<len(checks):
   item=checks[verify_index]
   f=current_f if current_f is not None else(parse(originals[item[1]])if item[0]=='original'else spair(item[1],item[2]));f=reduce_poly(f)
   if f:
    current_f=f;save('REJECTED_NATIVE_FINAL_VALIDATION',{'failed_check':item});print('REJECTED_NATIVE_FINAL_VALIDATION',item,flush=True);sys.exit(2)
   current_f=None;verify_index+=1
   if verify_index%20==0:save('IN_PROGRESS_NATIVE_FINAL_VALIDATION');print('NATIVE_Q_GB_FINAL_VALIDATION_PROGRESS',verify_index,len(checks),flush=True)
  standard=[m for m in ALLMON[BOUND]if not any(divides(lm,m)for lm in LM)];phase='complete';report=save('PASS_NATIVE_TRUNCATED_BUCHBERGER_AND_ORIGINAL_Q_INCLUSION',{'standard_degree_bound_monomials':[list(m)for m in standard],'standard_degree_bound_count':len(standard),'all_final_native_checks':len(checks),'scope':'QQ(k,tau) Truncatedatindicatedbound only. PositiveoriginalMacaulayrank andsourceboundresidue proofstillneededbeforeA0necessity.'});print(report['status'],'standard_degree_bound_count',len(standard),'checks',len(checks),'seconds',report['seconds_this_run'],flush=True)
except Pause as e:
 current_f=e.poly;save('PAUSED_'+e.reason+'_NO_COMPLETE_TRUNCATED_GB_PROOF');print('PAUSED_'+e.reason,'G',len(G),'phase',phase,'currentterms',len(current_f),'parameterterms',sum(len(p)for p in current_f.values()),'seconds',time.monotonic()-start,flush=True)
