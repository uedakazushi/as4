import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');R=D['ring'];v=D['variables'];prime=1009;Q=[];qp=[]
for parity in(0,1):
 rec=json.loads(Path('work/1209_lambda3_parity'+str(parity)+'_report.json').read_text())
 for vec in rec['vectors']:
  q=sum((R.domain.convert(_integer_rational_reconstruction(co,prime,s.ZZ))*v[j]*v[k]for co,(j,k)in zip(vec,rec['target_quadratics'])),R.zero);Q.append(q);qp.append((parity-1)%2)
Path('work/1212_lambda3_quadratic_candidates.json').write_text(json.dumps({'quadratics':list(map(str,Q)),'parities':qp},indent=2)+'\n');sv=D['symbols'];H=s.Matrix.vstack(*[s.hessian(q.as_expr(),sv)for q in Q]);ns=H.nullspace();print('COMMON_HESSIAN_RANK',H.rank(),'RADICAL',[list(map(str,a))for a in ns],flush=True)
par=rec['parities']
def pp(p):
 w={sum(a*b for a,b in zip(m,par))%2 for m in p.monoms()};assert len(w)==1;return next(iter(w))
def mod(co):
 co=s.QQ.to_sympy(co);return int(co.p)*pow(int(co.q)%prime,-1,prime)%prime
for target_parity in(0,1):
 sources=[p for p in D['generators']if pp(p)==target_parity];labels=[{'kind':'Pfaffian','generator':j,'multiplier':[]}for j,p in enumerate(D['generators'])if pp(p)==target_parity]
 for j,q in enumerate(Q):
  for a,b in combinations_with_replacement(range(15),2):
   if(qp[j]+par[a]+par[b])%2==target_parity:sources.append(q*v[a]*v[b]);labels.append({'kind':'quadratic','generator':j,'multiplier':[a,b]})
 indices=[j for j in range(15)if(1+par[j])%2==target_parity];targets=[D['pfaffian']*v[j]for j in indices];mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
 def row(p):
  out=[0]*len(mons)
  for m,co in p.terms():out[idx[m]]=mod(co)
  return out
 td=[row(p)for p in targets];M=nmod_mat([row(p)for p in sources],prime);print('SECOND_STAGE_MATRIX',target_parity,M.nrows(),M.ncols(),flush=True);E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,c in enumerate(rr)if c)for rr in ee];res=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]for rr in td],prime)*nmod_mat(ee,prime);N,dim=res.transpose().nullspace();vectors=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];print('SECOND_STAGE_LINEAR',target_parity,dim,indices,vectors,flush=True);Path('work/1212_lambda3_second_stage_parity'+str(target_parity)+'_report.json').write_text(json.dumps({'prime':prime,'source_labels':labels,'target_variable_indices':indices,'shape':[len(sources),len(mons)],'rank':rank,'nullity':dim,'vectors':vectors,'status':'Conditionalfinitefieldonly'},indent=2)+'\n')
