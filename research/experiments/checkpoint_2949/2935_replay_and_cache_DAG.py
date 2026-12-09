from pathlib import Path
import json,time,sys,sympy as s,itertools,heapq
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zraw=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zraw.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);fraw=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)];Z=[];F=[];LM=[];bycompact={};dag=[];heap=[];equations=[];seen=set();stats={'initial':0,'pairs':0,'reductions':0,'limit_remainders':0,'basis':0,'zero_lifts':0}
def mon(m,c=1):return ctx.from_dict({tuple(m):fmpq(c)})
def save():
 Path('work/2933_truncated_sparse_QQ_Buchberger.json').write_text(json.dumps({'status':'BOUNDED_EXACT_QQ_TRUNCATED_SPARSE_LIFTED_BUCHBERGER','statistics':stats,'source_common_eta_power':K,'source_normalizations':[[a,str(b)]for a,b in norm],'basis_derivation_DAG':dag,'nonzero_chart_equations':equations,'seconds':time.monotonic()-start},indent=2)+'\n')
def reduce_lift(r,full):
 reductions=[]
 for step in range(300):
  if not r:return r,full,reductions
  dd=r.to_dict();m=max(dd);co=dd[m];cp=m[:12];candidates=list(bycompact.get(cp,[]))
  if sum(cp)==5:
   for j in range(11):
    if cp[j]:mm=list(cp);mm[j]-=1;candidates.extend(bycompact.get(tuple(mm),[]))
  candidates=[k for k in candidates if all(a>=b for a,b in zip(m,LM[k]))]
  if not candidates:return r,full,reductions
  k=min(candidates,key=lambda k:len(Z[k]));q=mon(tuple(a-b for a,b in zip(m,LM[k])),co);r-=q*Z[k];full-=q*F[k];reductions.append([k,str(q)]);stats['reductions']+=1
  if len(r)>2500 or any(sum(m[-2:])>12 for m in r.to_dict()):stats['limit_remainders']+=1;return r,full,reductions
 stats['limit_remainders']+=1;return r,full,reductions
def keep(r,full,record):
 if not r:
  stats['zero_lifts']+=1
  if not full:return
  sv=int(min(m[11]for m in full.to_dict()));assert sv>=1;p=full//g[11]**sv;ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc
  if str(p)in seen:return
  seen.add(str(p));equations.append({'derivation':record,'u11_valuation':sv,'removed_eta_power':ep,'removed_rational_leading_coefficient':str(lc),'divided_equation':str(p),'compact_degree':int(max(sum(m[:12])for m in p.to_dict()))});print('SPARSE_TRUNCATED_QQ_NEW_NECESSITY',len(equations),equations[-1]['compact_degree'],len(p),len(Z),time.monotonic()-start,flush=True);return
 lc=r.leading_coefficient();r=r/lc;full=full/lc;m=max(r.to_dict());record['monic_divisor']=str(lc);assert ctx.from_dict({a:c for a,c in full.to_dict().items()if a[11]==0})==g[-1]**K*r
 j=len(Z)
 for i,mi in enumerate(LM):
  l=tuple(max(a,b)for a,b in zip(mi,m));cd=sum(l[:12]);pd=sum(l[-2:])
  if cd<=5 and pd<=8:heapq.heappush(heap,(cd,pd,len(Z[i])+len(r),i,j,l))
 Z.append(r);F.append(full);LM.append(m);dag.append(record);bycompact.setdefault(m[:12],[]).append(j);stats['basis']=len(Z)
import gzip,hashlib
parent=json.loads(Path('work/2933_truncated_sparse_QQ_Buchberger.json').read_text());assert parent['source_common_eta_power']==K;assert parent['source_normalizations']==[[a,str(b)]for a,b in norm]
def origin(rec):
 if rec['origin']=='original_Pf':return zraw[rec['source']],fraw[rec['source']]
 i,j=rec['parents'];a=fmpq_mpoly(rec['first_multiplier'],ctx);b=fmpq_mpoly(rec['second_multiplier'],ctx);return a*Z[i]+b*Z[j],a*F[i]+b*F[j]
for j,rec in enumerate(parent['basis_derivation_DAG']):
 z,f=origin(rec)
 for k,qs in rec['reductions']:
  assert 0<=k<j;q=fmpq_mpoly(qs,ctx);z-=q*Z[k];f-=q*F[k]
 lc=fmpq(rec['monic_divisor']);z=z/lc;f=f/lc;assert z and z.leading_coefficient()==1;assert ctx.from_dict({m:c for m,c in f.to_dict().items()if m[11]==0})==g[-1]**K*z;Z.append(z);F.append(f)
 if j%100==0:print('EXACT_ORIGINAL_DAG_BASIS_REPLAY',j,len(z),len(f),time.monotonic()-start,flush=True)
for j,eq in enumerate(parent['nonzero_chart_equations']):
 z,f=origin(eq['derivation'])
 for k,qs in eq['derivation']['reductions']:q=fmpq_mpoly(qs,ctx);z-=q*Z[k];f-=q*F[k]
 assert not z;p=fmpq_mpoly(eq['divided_equation'],ctx);assert f==fmpq(eq['removed_rational_leading_coefficient'])*g[11]**eq['u11_valuation']*g[-1]**eq['removed_eta_power']*p
print('EXACT_ORIGINAL_DAG_ALL_BASIS_AND_EQUATIONS_PASS',len(Z),len(parent['nonzero_chart_equations']),time.monotonic()-start,flush=True)
with gzip.open('work/2935_replayed_native_basis.json.gz','wt',compresslevel=3)as f:json.dump({'status':'EXACT_ORIGINAL_DAG_REPLAYED_NATIVE_BASIS','zero_basis':[str(p)for p in Z],'full_lifted_basis':[str(p)for p in F],'parent_sha256':hashlib.sha256(Path('work/2933_truncated_sparse_QQ_Buchberger.json').read_bytes()).hexdigest(),'parent':parent,'seconds':time.monotonic()-start},f)
Path('work/2935_replayed_native_basis_summary.json').write_text(json.dumps({'status':'PASS_EXACT_ORIGINAL_DAG_BASIS_AND_EQUATIONS_REPLAY','basis_count':len(Z),'equation_count':len(parent['nonzero_chart_equations']),'cache_bytes':Path('work/2935_replayed_native_basis.json.gz').stat().st_size,'seconds':time.monotonic()-start},indent=2)+'\n')
