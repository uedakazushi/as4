import sys,json,time,gc
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
v=s.symbols('v:15');R,*rv=ring(list(v),s.QQ);rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());Q=[R.from_expr(s.sympify(p,locals={str(x):x for x in v}))for p in rec['constraints']];odd=(2,3,4,5,7,8,9,10,13);low=(0,1,6);prime=1009

def mod(co):
 q=s.QQ.to_sympy(co);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
for degree in range(5,9):
 start=time.monotonic();sources=[];labels=[]
 for j,p in enumerate(Q):
  assert max(map(sum,p.monoms()))==4
  for k in odd:
   for mult in combinations_with_replacement(low,degree-5):
    pp=p*rv[k]
    for a in mult:pp*=rv[a]
    sources.append(pp);labels.append((j,k,mult))
 mons=sorted({m for p in sources for m in p.monoms()if sum(m[j]for j in odd)==3});idx={m:j for j,m in enumerate(mons)}
 def row(p):
  out=[0]*len(mons)
  for m,co in p.terms():
   if m in idx:out[idx[m]]=mod(co)
  return out
 M=nmod_mat([row(p)for p in sources],prime);print('LOW_SYZYGY_MATRIX',degree,M.nrows(),M.ncols(),flush=True);N,dim=M.transpose().nullspace();print('LOW_SYZYGY_DIM',degree,dim,flush=True);candidates=[]
 for col in range(dim):
  coeffs=[_integer_rational_reconstruction(int(N[j,col]),prime,s.ZZ)for j in range(len(sources))]
  if any(co is None for co in coeffs):candidates.append({'status':'rationalreconstructionpending'});continue
  answer=R.zero;terms=[]
  for j,co in enumerate(coeffs):
   if co:answer+=R.domain.convert(co)*sources[j];terms.append({'source':j,'coefficient':str(co)})
  if any(sum(m[j]for j in odd)!=1 for m in answer.monoms()):candidates.append({'status':'QQcubiccancellationfailed'});continue
  candidates.append({'status':'QQexactlinearidentity','polynomial':str(answer),'identity':terms});print('EXACT_LOW_LINEAR',degree,s.factor(answer.as_expr()),flush=True)
 Path('work/1227_lambda3_low_syzygy_degree'+str(degree)+'_report.json').write_text(json.dumps({'degree':degree,'prime':prime,'source_labels':labels,'shape':[len(sources),len(mons)],'nullity':dim,'candidates':candidates,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');del M,N,sources;gc.collect()
 if any(a.get('status')=='QQexactlinearidentity'and a.get('polynomial')!='0'for a in candidates):print('NONZERO_EXACT_LINEAR_FOUND',degree,flush=True);break
