"""Construct a truncated original-Q basis on tau=(k+1)^2/k."""
from pathlib import Path
from functools import lru_cache
from importlib.machinery import SourceFileLoader
import json,time,itertools,heapq,sys,math,hashlib
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
arith=SourceFileLoader('as4_curve_fraction','code/exact_parameter_fraction.py').load_module();pc=fmpz_mpoly_ctx.get(('k',));arith.PC=pc;arith.PZERO=pc.constant(0);arith.PONE=pc.constant(1);RF=arith.RF;ZERO,ONE=RF(),RF(1);start=time.monotonic();limit=float(sys.argv[1])if len(sys.argv)>1 else 90;bound=4;assert bound in[3,4];statepath=Path('work/6080_native_resonant_Pf_GB4_state.json');raw=json.load(open('work/6051_compact_GB_candidate_degree4.json'));priority=raw['variable_priority'];old=fmpz_mpoly_ctx.get(('k','tau'));kap=pc.gen(0)
@lru_cache(None)
def key(m):return sum(m),tuple(-m[j]for j in reversed(priority))
def div(a,b):return all(x<=y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
ALL={d:sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),d)},key=key,reverse=True)for d in[2,3,4]};G=[];LM=[];RED={};pairs=[];reductions=0;donepairs=0;current=None;currentpair=None;phase="Pf";source_index=0;precomputed_indices=[]

def encode(f):return[[list(m),c.encode()]for m,c in sorted(f.items(),key=lambda x:key(x[0]),reverse=True)]
def decode(v):return{tuple(m):RF(fmpz_mpoly(c[0],pc),fmpz_mpoly(c[1],pc))for m,c in v}
def insert(g):
 lm=max(g,key=key);lead=g[lm];g={m:c/lead for m,c in g.items()};j=len(G);G.append(g);LM.append(lm)
 for d,mons in ALL.items():
  if d<sum(lm):continue
  for m in mons:
   if m not in RED and div(lm,m):RED[m]=j,sub(m,lm)
 for i in range(j):
  lcm=tuple(max(a,b)for a,b in zip(lm,LM[i]));degree=sum(lcm)
  if degree<=bound and any(min(a,b)for a,b in zip(lm,LM[i])):heapq.heappush(pairs,(degree,i,j))
 print('CURVE_Q_GENERATOR',j,'degree',sum(lm),'wterms',len(g),'coefficient_terms',sum(c.complexity()for c in g.values()),'seconds',time.monotonic()-start,flush=True)

class Pause(Exception):pass
def reduce(f):
 global reductions
 while f:
  if time.monotonic()-start>limit:raise Pause()
  mons=[m for m in f if m in RED]
  if not mons:break
  m=max(mons,key=key);j,shift=RED[m];c=f.pop(m)
  for mm,co in G[j].items():
   if mm==LM[j]:continue
   at=add(mm,shift);v=f.get(at,ZERO)-c*co
   if v:f[at]=v
   elif at in f:del f[at]
  reductions+=1
  if reductions%100==0:print('CURVE_Q_REDUCTIONS',reductions,'G',len(G),'pending',len(pairs),'seconds',time.monotonic()-start,flush=True)
 return f

def spair(i,j):
 lc=tuple(max(a,b)for a,b in zip(LM[i],LM[j]));a,b=sub(lc,LM[i]),sub(lc,LM[j]);f={add(m,a):c for m,c in G[i].items()}
 for m,c in G[j].items():
  at=add(m,b);v=f.get(at,ZERO)-c
  if v:f[at]=v
  elif at in f:del f[at]
 return f

cases=[RF(),RF(1),RF(-1),RF(6,9),RF((kap-1)*(kap+2),(kap-1)*(kap-3)),RF(2*(kap+1),3*(kap-2))]
for a in cases:
 for b in cases:
  for value,num,den in[(a+b,a.num*b.den+b.num*a.den,a.den*b.den),(a*b,a.num*b.num,a.den*b.den)]:assert value.num*den==num*value.den
  if b:
   value=a/b;assert value.num*(a.den*b.num)==a.num*b.den*value.den
print('PASS_UNIVARIATE_RF_CROSS_PRODUCT_CONTROLS',flush=True)
seed=[]
for row in raw['generators'][:15]:
 p={tuple(m):fmpz_mpoly(t,old)for m,t in row};M=max(int(e[1])for p0 in p.values()for e in p0.to_dict());g={}
 for m,p0 in p.items():
  val=sum((int(c)*kap**(int(e[0])+M-int(e[1]))*(kap+1)**(2*int(e[1]))for e,c in p0.to_dict().items()),pc.constant(0))
  if val:g[m]=val
 content=min(g.values(),key=len)
 for p0 in g.values():content=content.gcd(p0)
 seed.append({m:RF(c//content)for m,c in g.items()})
seedhash=hashlib.sha256(json.dumps([priority,[encode(g)for g in seed]]).encode()).hexdigest()
# Bind first15 directly to the complete original annihilator, before specializing.
N=json.load(open('work/6026_exact_quadric_annihilator_verified.json'))['annihilator_coefficient_columns'];mons=json.load(open('work/6017_quadric_monomial_rows.json'))['monomials'];mons=[tuple(m)for m in mons];qc=fmpq_mpoly_ctx.get(('k','tau'));qzero=qc.constant(0)
for row in raw['generators'][:15]:
 p={tuple(m):fmpq_mpoly(t,qc)for m,t in row}
 for n in N:assert not sum((p.get(m,qzero)*fmpq_mpoly(c,qc)for m,c in zip(mons,n)),qzero)
frame=json.load(open('work/6077_resonant_double_low_frame_model.json'))['quadric_frame_proof'];assert frame['ranks_A_N_B_at_curve_point']==[15,30,15]
assert nmod_mat([[int(g.get(m,ZERO).num(8))%1009 for m in ALL[2]]for g in seed],1009).rank()==15

def save(status):
 r={'status':status,'coefficient_field':'QQ(k), tau=(k+1)^2/k','phase':phase,'Pf_source_index':source_index,'precomputed_Pf_Q_NF_indices':precomputed_indices,'bound':bound,'seed_sha256':seedhash,'variable_priority':priority,'generators':[encode(g)for g in G],'leading_monomials':[list(m)for m in LM],'pending_pairs':[list(v)for v in pairs],'current_pair':currentpair,'current_polynomial':encode(current)if current is not None else None,'reductions':reductions,'pairs_processed':donepairs,'seconds_this_run':time.monotonic()-start,'first15_original_Q_space_proved_by_450_exact_annihilator_products_and_curve_point_ranks':True,'scope':'EveryconstructedgeneratorbelongsoriginalQ+Pf33idealovercurvefieldbyexactS-pair/Pfreduction. Degree3parentcheckedprefix; all4pairsneededforfulltruncated4. Noallclosed/fullcandidateclassification.'}
 if status.startswith('PASS_'):r['standard_degree_bound_monomials']=[list(m)for m in ALL[bound]if m not in RED];r['standard_degree_bound_count']=len(r['standard_degree_bound_monomials'])
 tmp=statepath.with_suffix('.tmp');tmp.write_text(json.dumps(r,indent=2)+'\n');tmp.replace(statepath);return r
if statepath.exists():
 s=json.load(open(statepath));assert s['seed_sha256']==seedhash
 for g in s['generators']:insert(decode(g))
 pairs=[tuple(p)for p in s['pending_pairs']];heapq.heapify(pairs);currentpair=s['current_pair'];current=decode(s['current_polynomial'])if s['current_polynomial']is not None else None;reductions=s['reductions'];donepairs=s['pairs_processed'];phase=s['phase'];source_index=s['Pf_source_index'];precomputed_indices=s.get('precomputed_Pf_Q_NF_indices',[])
else:
 parentpath=Path('work/6079_native_resonant_curve_Q_GB3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_ORIGINAL_CURVE_Q_TRUNCATED_GB'and parent['standard_degree_bound_count']==49 and parent['seed_sha256']==seedhash
 for g in parent['generators']:insert(decode(g))
 pairs=[p for p in pairs if p[0]==4];heapq.heapify(pairs);donepairs=parent['pairs_processed'];reductions=parent['reductions']
 print('INHERITED_NATIVE_CURVE_Q3',len(G),'degree4pairs',len(pairs),flush=True)
model=json.load(open('work/6077_resonant_double_low_frame_model.json'));fullctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',))
def parse_curve(text):
 p=fmpq_mpoly(text,fullctx);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:9])),{})[(int(ex[9]),)]=int(c*D)
 return{m:RF(pc.from_dict(dd))for m,dd in groups.items()}
try:
 while phase=='Pf'and source_index<33:
  if current is None:
   prepath=Path('work/6082_original_Pf_Q_normal_forms')/(str(source_index)+'.json')
   if prepath.exists():
    pre=json.load(open(prepath));assert pre['status']=='PASS_NATIVE_ORIGINAL_PF_REDUCED_BY_KNOWN_ORIGINAL_Q_BASIS'and pre['source_index']==source_index
    assert pre['model_sha256']==hashlib.sha256(Path('work/6077_resonant_double_low_frame_model.json').read_bytes()).hexdigest()and pre['Q3_parent_sha256']==hashlib.sha256(Path('work/6079_native_resonant_curve_Q_GB3_state.json').read_bytes()).hexdigest()
    current=decode(pre['polynomial']);precomputed_indices.append(source_index);print('USING_NATIVE_PRECOMPUTED_Q_NORMAL_FORM',source_index,flush=True)
   else:current=parse_curve(model['original_Pf33'][source_index])
  current=reduce(current)
  if current:insert(current)
  current=None;source_index+=1;save('IN_PROGRESS_NATIVE_ORIGINAL_PF_INSERTION')
  print('ORIGINAL_PF_SOURCE_INSERTED',source_index,'G',len(G),'seconds',time.monotonic()-start,flush=True)
 if phase=='Pf':phase='source_complete'
 if phase=='source_complete'and '--complete-GB'not in sys.argv:
  r=save('PASS_NATIVE_ALL33_PF_INSERTED_KNOWN_IDEAL_GENERATORS_NOT_FULL_GB4');print(r['status'],'G',len(G),'standard4',r['standard_degree_bound_count'],'seconds',r['seconds_this_run'],flush=True);sys.exit(0)
 phase='pairs'

 while pairs or current is not None:
  if current is None:
   degree,i,j=heapq.heappop(pairs);currentpair=[i,j];current=spair(i,j)
  current=reduce(current)
  if current:insert(current)
  current=None;currentpair=None;donepairs+=1
  if donepairs%10==0:save('IN_PROGRESS_NATIVE_CURVE_Q_GB')
 r=save('PASS_NATIVE_ORIGINAL_CURVE_Q_PLUS_PF33_TRUNCATED_GB4');print(r['status'],'degree',bound,'G',len(G),'standard',r['standard_degree_bound_count'],'seconds',r['seconds_this_run'],flush=True)
except Pause:
 r=save('PAUSED_TIMEGUARD_NATIVE_CURVE_Q_PF_GB4_INCOMPLETE');print(r['status'],'G',len(G),'pairs',len(pairs),'seconds',r['seconds_this_run'],flush=True)
