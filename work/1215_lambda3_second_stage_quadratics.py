import sys,json,time,gc
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');R=D['ring'];v=D['variables'];prime=1009;rec=json.loads(Path('work/1212_lambda3_quadratic_candidates.json').read_text());Q=[R.from_expr(s.sympify(q,locals={str(x):x for x in D['symbols']}))for q in rec['quadratics']];qp=rec['parities'];par=json.loads(Path('work/1209_lambda3_parity0_report.json').read_text())['parities'];target_parity=int(sys.argv[1])if len(sys.argv)>1 else 1

def pp(p):
 a={sum(e*a for e,a in zip(m,par))%2 for m in p.monoms()};assert len(a)==1;return next(iter(a))
def mod(co):
 q=s.QQ.to_sympy(co);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
start=time.monotonic();sources=[];source_labels=[]
for j,p in enumerate(D['generators']):
 a=pp(p)
 for k in range(15):
  if(a+par[k])%2==target_parity:sources.append(p*v[k]);source_labels.append({'kind':'Pfaffian','generator':j,'multiplier':[k]})
for j,q in enumerate(Q):
 for subset in combinations_with_replacement(range(15),3):
  if(qp[j]+sum(par[k]for k in subset))%2!=target_parity:continue
  p=q
  for k in subset:p*=v[k]
  sources.append(p);source_labels.append({'kind':'quadratic','generator':j,'multiplier':subset})
labels=[(j,k)for j,k in combinations_with_replacement(range(15),2)if(1+par[j]+par[k])%2==target_parity];targets=[v[j]*v[k]*D['pfaffian']for j,k in labels];F=v[0]-v[1]+v[6];extra=F*F*D['pfaffian']if target_parity==1 else None;mons=sorted({m for p in sources+targets+([extra]if extra is not None else[])for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
def row(p):
 rr=[0]*len(mons)
 for m,c in p.terms():rr[idx[m]]=mod(c)
 return rr
M=nmod_mat([row(p)for p in sources],prime);td=[row(p)for p in targets+([extra]if extra is not None else[])];print('SECOND_STAGE5_MATRIX',target_parity,M.nrows(),M.ncols(),'SETUP',round(time.monotonic()-start,2),flush=True);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];lam=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in td],prime);res=nmod_mat(td,prime)-lam*E;del E,lam;gc.collect();print('SECOND_STAGE5_RANK',rank,'F_SQUARED_MEMBER',None if extra is None else not any(res[len(targets),j]for j in range(res.ncols())),flush=True);last=1 if extra is not None else 0;out=nmod_mat([[res[j,k]for k in range(res.ncols())]for j in range(len(targets))],prime);N,dim=out.transpose().nullspace();vectors=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];report={'prime':prime,'parity':target_parity,'source_labels':source_labels,'target_quadratics':labels,'shape':[len(sources),len(mons)],'rank':rank,'nullity':dim,'vectors':vectors,'F_squared_member':None if extra is None else not any(res[len(targets),j]for j in range(res.ncols())),'elapsed_seconds':time.monotonic()-start,'status':'FinitefieldnecessitydiscoverywithfiveQQcertifiedquadratics'};Path('work/1215_lambda3_second_stage_parity'+str(target_parity)+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print('SECOND_STAGE5_QUADRATIC_SPACE',dim,'ELAPSED',round(time.monotonic()-start,2),flush=True)
