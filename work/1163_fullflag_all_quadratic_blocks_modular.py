import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=[w[1]for w in D['weights']];prime=1009

def mod(co):
 co=s.QQ.to_sympy(co);return int(co.p)*pow(int(co.q)%prime,-1,prime)%prime
for name,degree,target_d in(('quadratic_d1',5,5),('quadratic_d3',5,7),('quadratic_d4',5,8),('quadratic_d5',5,9),('quadratic_d6',5,10)):
 multipliers=[]
 for subset in combinations_with_replacement(range(15),degree-4):
  mon=R.one
  for j in subset:mon*=v[j]
  multipliers.append((sum(weights[j]for j in subset),subset,mon))
 selected=[]
 for j,p in enumerate(D['generators']):
  w=sum(e*a for e,a in zip(p.monoms()[0],weights))
  for k,subset,m in multipliers:
   if w+k==target_d:selected.append((j,subset,p*m))
 targets=[];labels=[]
 for subset in combinations_with_replacement(range(15),degree-3):
  if sum(weights[j]for j in subset)!=target_d-4:continue
  mon=R.one
  for j in subset:mon*=v[j]
  labels.append(str(mon));targets.append(mon*D['pfaffian'])
 mons=sorted({m for j,k,p in selected for m in p.monoms()}|{m for p in targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
 def row(p):
  out=[0]*len(mons)
  for m,c in p.terms():out[idx[m]]=mod(c)
  return out
 data=[row(p)for j,k,p in selected];td=[row(p)for p in targets];M=nmod_mat(data,prime);print(name,'MATRIX',M.nrows(),M.ncols(),'TARGETS',len(targets),flush=True);E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,c in enumerate(rr)if c)for rr in ee];res=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]for rr in td],prime)*nmod_mat(ee,prime);N,dim=res.transpose().nullspace();vec=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];print(name,'RANK',rank,'NECESSARY_SPACE',dim,'LABELS',labels,'VECTORS',vec,flush=True);Path('work/1163_'+name+'_report.json').write_text(json.dumps({'prime':prime,'shape':[M.nrows(),M.ncols()],'rank':rank,'labels':labels,'nullity':dim,'vectors':vec},indent=2)+'\n')
