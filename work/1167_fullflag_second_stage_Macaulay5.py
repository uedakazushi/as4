import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=[w[1]for w in D['weights']];prime=1009;loc={str(x):x for x in D['symbols']};Q=[R.from_expr(s.sympify(q,locals=loc))for q in json.loads(Path('work/1164_fullflag_second_saturation_identity_report.json').read_text())['quadratic_candidates']];rows=[]
for p in D['generators']:
 w=sum(e*a for e,a in zip(p.monoms()[0],weights))
 for j in range(15):
  if w+weights[j]==4:rows.append(p*v[j])
for p in Q:
 w=sum(e*a for e,a in zip(p.monoms()[0],weights))
 for subset in combinations_with_replacement(range(15),3):
  if w+sum(weights[j]for j in subset)!=4:continue
  pp=p
  for j in subset:pp*=v[j]
  rows.append(pp)
labels=[v[a]*v[b]for a,b in combinations_with_replacement((0,1,6),2)];targets=[q*D['pfaffian']for q in labels];mons=sorted({m for p in rows+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
def mod(co):
 co=s.QQ.to_sympy(co);return int(co.p)*pow(int(co.q)%prime,-1,prime)%prime
def row(p):
 out=[0]*len(mons)
 for m,c in p.terms():out[idx[m]]=mod(c)
 return out
M=nmod_mat([row(p)for p in rows],prime);td=[row(p)for p in targets];E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,c in enumerate(rr)if c)for rr in ee];res=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]for rr in td],prime)*nmod_mat(ee,prime);N,dim=res.transpose().nullspace();vec=[[int(N[j,k])for j in range(6)]for k in range(dim)];f2=(v[0]-v[1]+v[6])**2*D['pfaffian'];tf=row(f2);rest=nmod_mat([tf],prime)-nmod_mat([[tf[j]for j in piv]],prime)*nmod_mat(ee,prime);print('SECOND_STAGE_MAC5',M.nrows(),M.ncols(),'RANK',rank,'LOWQUAD_SPACE',dim,'VECTORS',vec,'F_SQUARED_P',not any(rest),flush=True);Path('work/1167_fullflag_second_stage_Macaulay5_report.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY','prime':prime,'rank':rank,'shape':[M.nrows(),M.ncols()],'labels':list(map(str,labels)),'vectors':vec,'F_squared_P_member':not any(rest),'assumption':'The five earlier quadratic candidates are treated as input constraints;their QQ membership is unproved.'},indent=2)+'\n')
