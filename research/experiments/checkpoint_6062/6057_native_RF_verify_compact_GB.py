"""Verify a degree-four GB proposal in QQ(k,tau), using individual fractions."""
from pathlib import Path
from functools import lru_cache
import sys,json,time,hashlib,itertools,math
from flint import fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly
from importlib.machinery import SourceFileLoader
arith=SourceFileLoader('as4_parameter_rf','work/6056_exact_parameter_RF.py').load_module()
RF,PC,ZERO,ONE=arith.RF,arith.PC,arith.ZERO,arith.ONE
start=time.monotonic();limit=float(sys.argv[1])if len(sys.argv)>1 else 90.;candidate_path=Path('work/6051_compact_GB_candidate_degree4.json');candidate=json.load(open(candidate_path));priority=candidate['variable_priority'];raw=candidate['generators'];source_hash=hashlib.sha256(json.dumps([priority,raw]).encode()).hexdigest();statepath=Path('work/6057_native_RF_GB4_state.json');qc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));verify_index=0;current=None;reductions=0;negative_control=False
@lru_cache(None)
def key(m):return(sum(m),tuple(-m[j]for j in reversed(priority)))
def divides(a,b):return all(x<=y for x,y in zip(a,b))
def addex(a,b):return tuple(x+y for x,y in zip(a,b))
def subex(a,b):return tuple(x-y for x,y in zip(a,b))
G=[];LM=[]
for encoded in raw:
 p={tuple(m):fmpz_mpoly(s,PC)for m,s in encoded};lm=max(p,key=key);lc=p[lm];g={m:RF(v,lc)for m,v in p.items()};assert g[lm]==ONE;G.append(g);LM.append(lm)
assert len(G)==41 and all(len({sum(m)for m in g})==1 and sum(lm)<=4 for g,lm in zip(G,LM));ALLMON={d:sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),d)},key=key,reverse=True)for d in[2,3,4]};RED={}
for j,lm in enumerate(LM):
 for d,mons in ALLMON.items():
  if d<sum(lm):continue
  for m in mons:
   if m not in RED and divides(lm,m):RED[m]=(j,subex(m,lm))
def parse(text):
 p=fmpq_mpoly(text,qc);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:9])),{})[tuple(map(int,ex[9:]))]=int(c*D)
 return{m:RF(PC.from_dict(dd))for m,dd in groups.items()}
def spair(i,j):
 ma,mb=LM[i],LM[j];lc=tuple(max(a,b)for a,b in zip(ma,mb));sa,sb=subex(lc,ma),subex(lc,mb);f={addex(m,sa):v for m,v in G[i].items()}
 for m,v in G[j].items():
  at=addex(m,sb);vnew=f.get(at,ZERO)-v
  if vnew:f[at]=vnew
  elif at in f:del f[at]
 return f
class Pause(Exception):
 def __init__(self,poly,reason):self.poly=poly;self.reason=reason
def reduce_poly(f):
 global reductions
 while f:
  if time.monotonic()-start>limit:raise Pause(f,'TIMEGUARD')
  if sum(v.complexity()for v in f.values())>1500000:raise Pause(f,'RF_PARAMETER_SIZEGUARD')
  mons=[m for m in f if m in RED]
  if not mons:return f
  m=max(mons,key=key);j,shift=RED[m];c=f.pop(m)
  for mm,v in G[j].items():
   if mm==LM[j]:continue
   at=addex(mm,shift);vv=f.get(at,ZERO)-c*v
   if vv:f[at]=vv
   elif at in f:del f[at]
  reductions+=1
  if reductions%20==0:print('RF_GB_PROGRESS','check',verify_index,'reductions',reductions,'wterms',len(f),'fractionterms',sum(v.complexity()for v in f.values()),'seconds',time.monotonic()-start,flush=True)
 return f
def encode(f):return[[list(m),v.encode()]for m,v in sorted(f.items(),key=lambda t:key(t[0]),reverse=True)]
def decode(f):return{tuple(m):RF.decode(v)for m,v in f}
originals=json.load(open('work/5889_double_surface_conditional_model.json'))['quadrics'];checks=[('original',j)for j in range(15)]
for i in range(len(G)):
 for j in range(i):
  if sum(max(a,b)for a,b in zip(LM[i],LM[j]))<=4 and not all(min(a,b)==0 for a,b in zip(LM[i],LM[j])):checks.append(('pair',j,i))
def save(status,extra=None):
 report={'status':status,'source_sha256':source_hash,'generator_source':str(candidate_path),'generator_count':41,'verify_index':verify_index,'check_count':len(checks),'current_polynomial':encode(current)if current is not None else None,'reductions':reductions,'negative_standard_monomial_control_passed':negative_control,'arithmetic_stats':arith.STATS.copy(),'seconds_this_run':time.monotonic()-start,'arithmetic_source_sha256':hashlib.sha256(Path('work/6056_exact_parameter_RF.py').read_bytes()).hexdigest()}
 if extra:report.update(extra)
 tmp=statepath.with_suffix('.tmp');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(statepath);return report
if statepath.exists():
 s=json.load(open(statepath));assert s['source_sha256']==source_hash;verify_index=s['verify_index'];current=decode(s['current_polynomial'])if s['current_polynomial']is not None else None;reductions=s['reductions'];negative_control=s['negative_standard_monomial_control_passed'];print('RF_GB_RESUME',verify_index,len(checks),'seconds_load',time.monotonic()-start,flush=True)
else:print('RF_GB_START_ALL_CHECKS',len(checks),'seconds_load',time.monotonic()-start,flush=True)
try:
 if not negative_control:
  # A corrupted quadratic must survive reduction: Q0+one standard monomial.
  m=next(m for m in ALLMON[2]if m not in RED);f=parse(originals[0]);f[m]=f.get(m,ZERO)+ONE;nf=reduce_poly(f);assert set(nf)=={m}and nf[m]==ONE;negative_control=True;save('RF_ARITHMETIC_ACTUAL_MODEL_NEGATIVE_CONTROL_PASS')
 while verify_index<len(checks):
  item=checks[verify_index];f=current if current is not None else(parse(originals[item[1]])if item[0]=='original'else spair(item[1],item[2]));nf=reduce_poly(f)
  if nf:
   current=nf;save('REJECTED_NATIVE_RF_GB_GATE',{'failed_check':item});print('REJECTED_NATIVE_RF_GB_GATE',item,'terms',len(nf),flush=True);sys.exit(2)
  current=None;verify_index+=1
  if verify_index%5==0:save('IN_PROGRESS_NATIVE_RF_GB_GATES');print('RF_GB_CHECKS_PASS',verify_index,len(checks),'seconds',time.monotonic()-start,flush=True)
 standard=[m for m in ALLMON[4]if m not in RED];report=save('PASS_ALL_NATIVE_RF_TRUNCATED_GB4_AND_ORIGINAL_Q_GATES',{'standard_degree4_count':len(standard),'standard_degree4_monomials':[list(m)for m in standard],'scope':'QQ(k,tau), homogeneousdegree<=4. PositiveQ4rank433/sourcebinding and targetresidual proofstillrequiredforA0necessity.'});print(report['status'],'standard4',len(standard),'checks',len(checks),'seconds',report['seconds_this_run'],flush=True)
except Pause as e:
 current=e.poly;save('PAUSED_'+e.reason+'_NATIVE_RF_GB4_INCOMPLETE');print('PAUSED_'+e.reason,'check',verify_index,'wterms',len(current),'fractionterms',sum(v.complexity()for v in current.values()),'seconds',time.monotonic()-start,flush=True)
