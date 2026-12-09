from pathlib import Path
import json,time,sys,sympy as s
from flint import nmod_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];cubics.append(fmpq_mpoly(json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text())['results'][0]['new_cubic']['polynomial'],ctx));assert len(cubics)==55
extra=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());quartics=[fmpq_mpoly(r['divided_equation'],ctx)for r in extra['nonzero_chart_equations']if r['compact_degree']==4];assert len(quartics)==472
import gzip
with gzip.open('work/2960_cubic_cache.json.gz','rt')as st:old_cubic_module=json.load(st)
cubics=[fmpq_mpoly(v['polynomial'],ctx)for v in old_cubic_module['basis']]
assert len(cubics)==15
cubics.append(fmpq_mpoly(json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text())['primitive_row']['polynomial'],ctx));cubics.append(fmpq_mpoly(json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text())['results'][0]['new_cubic']['polynomial'],ctx));assert len(cubics)==17
sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)]+quartics;assert len(sources)==1171
polys=[];descriptors=[];seen=set()
for i,p in enumerate(sources):
 mon=p.term_content().monoms()[0];ax,ae=map(int,mon[-2:]);p=p//(g[-2]**ax*g[-1]**ae);lc=p.leading_coefficient();p=p/lc
 for a,b in [(0,0),(1,0),(0,1)]:
  q=p*g[-2]**a*g[-1]**b
  key=str(q)
  if key in seen:continue
  seen.add(key);polys.append(q);descriptors.append([i,ax,ae,str(lc),a,b])
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];target_mons=[(a,total-a)for total in range(4)for a in range(total+1)];P=nn['SS'];mon=P.term_content().monoms()[0];P=P//(g[-2]**mon[-2]*g[-1]**mon[-1]);targetdesc=[(i,a,b)for i in range(5)for a,b in target_mons];targets=[P*forms[i]*g[-2]**a*g[-1]**b for i,a,b in targetdesc];allp=polys+targets;dicts=[p.to_dict()for p in allp];mons=sorted(set(m for dd in dicts for m in dd));where={m:i for i,m in enumerate(mons)};prime=1000000007
shape=[len(mons),len(allp)];print('COMPRESSED17_ALL472_AFFINE_PROBE_SHAPE',shape,'GB',len(mons)*len(allp)*8/1e9,time.monotonic()-start,flush=True)
assert len(mons)*len(allp)*8<5_500_000_000
A=nmod_mat(len(mons),len(allp),prime);inverses={}
for j,dd in enumerate(dicts):
 for m,c in dd.items():
  den=int(c.denominator)
  if den not in inverses:inverses[den]=pow(den,-1,prime)
  A[where[m],j]=int(c.numerator)*inverses[den]%prime
print('COMPRESSED17_ALL472_AFFINE_MATRIX_READY',time.monotonic()-start,flush=True);RR,rank=A.rref();j=0;cols=[]
for i in range(rank):
 while not RR[i,j]:j+=1
 cols.append(j);j+=1
free=[j for j in range(len(polys),len(allp))if j not in cols];out={'status':'GF_ONLY_RELATIONS_NOT_QQ_PROOF'if free else'NO_RELATION_IN_COMPRESSED17_COMPRESSED17_ALL472_AFFINE_ANSATZ','prime':prime,'shape':shape,'rank':rank,'source_polynomials_after_dedup':len(polys),'target_free_columns':free,'target_descriptors':targetdesc,'source_descriptors':descriptors,'seconds':time.monotonic()-start};Path('work/3127_all472_global_affine_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],rank,[(i,targetdesc[i-len(polys)])for i in free],out['seconds'],flush=True)
