import sys,json,time;sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
prime=1009
def mod(co):
 q=s.QQ.to_sympy(co);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
def run(name):
 D=build_model(False,name);R=D['ring'];v=D['variables'];selected=[]
 if name=='simple3_lambda3':
  selected=[(j,None,p)for j,p in enumerate(D['generators'])];targets=[p*D['pfaffian']for p in v];labels=[str(p)for p in v]
 else:
  weights=D['weights'];wanted=(16,4)
  for j,p in enumerate(D['generators']):
   m=p.monoms()[0];weight=tuple(sum(m[k]*weights[k][a]for k in range(15))for a in range(2))
   for k,w in enumerate(weights):
    if tuple(a+b for a,b in zip(weight,w))==wanted:selected.append((j,k,p*v[k]))
  labels=[];targets=[]
  for j,k in combinations_with_replacement((0,1,6),2):labels.append(str(v[j]*v[k]));targets.append(v[j]*v[k]*D['pfaffian'])
 monoms=sorted({m for j,k,p in selected for m in p.monoms()}|{m for p in targets for m in p.monoms()});idx={m:j for j,m in enumerate(monoms)}
 def row(p):
  out=[0]*len(monoms)
  for m,co in p.terms():out[idx[m]]=mod(co)
  return out
 data=[row(p)for j,k,p in selected];td=[row(p)for p in targets];M=nmod_mat(data,prime);E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,x in enumerate(rr)if x)for rr in ee];B=nmod_mat(ee,prime);lam=nmod_mat([[rr[j]for j in piv]for rr in td],prime);res=nmod_mat(td,prime)-lam*B;N,dim=res.transpose().nullspace();vectors=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];print(name,'MATRIX',M.nrows(),M.ncols(),'RANK',rank,'NECESSARY_TARGET_SPACE',dim,'LABELS',labels,'VECTORS',vectors,flush=True);Path('work/1159_'+name+'_saturation_linear_search_report.json').write_text(json.dumps({'prime':prime,'shape':[M.nrows(),M.ncols()],'rank':rank,'labels':labels,'nullity':dim,'vectors':vectors},indent=2)+'\n')
for name in('simple3_flag_full','simple3_lambda3'):run(name)
