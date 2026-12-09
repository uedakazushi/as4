from pathlib import Path
import json,time,sys,sympy as s,itertools
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zero=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zero.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);full=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)];lm=[max(p.to_dict())for p in zero];complexity=[len(p)for p in zero];order=sorted(range(495),key=lambda k:complexity[k]);pairs=[]
for i,j in itertools.combinations(range(495),2):
 l=tuple(max(a,b)for a,b in zip(lm[i],lm[j]));cd=sum(l[:12])
 if cd==5 and sum(l[-2:])<=7:pairs.append((complexity[i]+complexity[j],i,j,l))
pairs.sort();print('SPARSE_QQ_LINEAR_COMPACT_S_PAIRS',len(pairs),time.monotonic()-start,flush=True);out=[];seen=set();stats={'tested':0,'zero_remainders':0,'nonzero_full_lifts':0,'new_unique_equations':0,'nonreducible_remainders':0,'reduction_limit':0}
def mon(m,c=1):return ctx.from_dict({tuple(m):fmpq(c)})
for score,i,j,l in pairs:
 if time.monotonic()-start>100:break
 a=mon(tuple(c-b for c,b in zip(l,lm[i])));b=mon(tuple(c-b for c,b in zip(l,lm[j])));r=a*zero[i]-b*zero[j];lift=a*full[i]-b*full[j];w={i:a,j:-b};stats['tested']+=1
 for step in range(60):
  if not r:break
  m=max(r.to_dict());chosen=next((k for k in order if all(a>=b for a,b in zip(m,lm[k]))),None)
  if chosen is None:stats['nonreducible_remainders']+=1;break
  q,rnew=divmod(r,zero[chosen]);assert q;r=rnew;lift-=q*full[chosen];w[chosen]=w.get(chosen,ctx.constant(0))-q
 else:stats['reduction_limit']+=1
 if r:continue
 stats['zero_remainders']+=1
 if not lift:continue
 stats['nonzero_full_lifts']+=1;sv=int(min(m[11]for m in lift.to_dict()));assert sv>=1;p=lift//g[11]**sv;ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc;key=str(p)
 if key in seen:continue
 seen.add(key);out.append({'initial_pair':[i,j],'original_normalization_common_eta_power':K,'witness':[[k,str(v)]for k,v in w.items()if v],'u11_valuation':sv,'removed_eta_power':ep,'removed_rational_leading_coefficient':str(lc),'divided_equation':key,'compact_degree':int(max(sum(m[:12])for m in p.to_dict()))});stats['new_unique_equations']=len(out);print('EXACT_QQ_SPARSE_LINEAR_SYZYGY_NEW_LIFT',len(out),stats['tested'],len(w),sv,len(p),time.monotonic()-start,flush=True)
 if len(out)%5==0:Path('work/2929_sparse_zero_Pf_S_pairs.json').write_text(json.dumps({'status':'PARTIAL_EXACT_QQ_SPARSE_LINEAR_COMPACT_SYZYGY_LIFTS','statistics':stats,'source_normalizations':[[a,str(b)]for a,b in norm],'nonzero_chart_equations':out,'seconds':time.monotonic()-start},indent=2)+'\n')
Path('work/2929_sparse_zero_Pf_S_pairs.json').write_text(json.dumps({'status':'BOUNDED_EXACT_QQ_SPARSE_LINEAR_COMPACT_SYZYGY_LIFTS','statistics':stats,'source_normalizations':[[a,str(b)]for a,b in norm],'nonzero_chart_equations':out,'seconds':time.monotonic()-start},indent=2)+'\n');print('SPARSE_LINEAR_COMPACT_SYZYGY_EXPLORATION_DONE',stats,time.monotonic()-start,flush=True)
