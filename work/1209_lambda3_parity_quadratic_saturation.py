import sys,json,time,gc
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');R=D['ring'];v=D['variables'];fw=[0,0,0,1,1,1,0,0,1,0,1,1];parities=[(fw[a]+fw[b])%2 for a,b in D['free_pairs']];prime=1009

def parity(p):
 pp={sum(e*a for e,a in zip(m,parities))%2 for m in p.monoms()};assert len(pp)==1;return next(iter(pp))
assert parity(D['pfaffian'])==1

def mod(co):
 q=s.QQ.to_sympy(co);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
for target_parity in(0,1):
 start=time.monotonic();sources=[];source_labels=[]
 for j,p in enumerate(D['generators']):
  a=parity(p)
  for k in range(15):
   if(a+parities[k])%2==target_parity:sources.append(p*v[k]);source_labels.append((j,k))
 targets=[];labels=[]
 for j,k in combinations_with_replacement(range(15),2):
  if(1+parities[j]+parities[k])%2==target_parity:targets.append(v[j]*v[k]*D['pfaffian']);labels.append((j,k))
 mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
 def row(p):
  rr=[0]*len(mons)
  for m,co in p.terms():rr[idx[m]]=mod(co)
  return rr
 data=[row(p)for p in sources];td=[row(p)for p in targets];M=nmod_mat(data,prime);del data;gc.collect();print('MATRIX',target_parity,M.nrows(),M.ncols(),'TARGETS',len(targets),'SETUP',round(time.monotonic()-start,2),flush=True);E,rank=M.rref();del M;gc.collect();ee=E.tolist()[:rank];del E;gc.collect();piv=[next(j for j,co in enumerate(rr)if co)for rr in ee];res=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]for rr in td],prime)*nmod_mat(ee,prime);del ee;gc.collect();N,dim=res.transpose().nullspace();vectors=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];report={'prime':prime,'parities':parities,'target_parity':target_parity,'source_labels':source_labels,'shape':[len(sources),len(mons)],'rank':rank,'target_quadratics':labels,'nullity':dim,'vectors':vectors,'elapsed_seconds':time.monotonic()-start,'status':'Finitefielddiscoveryonly;nocharacteristiczeroidentityyet'};Path('work/1209_lambda3_parity'+str(target_parity)+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print('NECESSARY_TARGET_SPACE',target_parity,dim,'ELAPSED',round(time.monotonic()-start,2),'VECTORS',vectors,flush=True)
