import json,sympy as s,time
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
from flint import nmod_mat
r,t,A,C,b,h=s.symbols('r s A C b h');K=s.QQ.frac_field(r,t);R,*rv=ring([A,C,b,h],s.QQ);loc={str(q):q for q in(r,t,A,C,b,h)};data=json.loads(Path('work/1424_lambda3_new_module_relative_quadrics_report.json').read_text());Q=[R.from_expr(s.cancel(s.sympify(q,locals=loc).subs({r:2,t:4})))for q in data['constraints']];P=R.from_expr(s.cancel(s.sympify(data['Pnum'],locals=loc).subs({r:2,t:4})));AC=rv[0]*rv[1]
for kind,target,maxodd,parity in [('AC',AC,4,0),('PAC',P*AC,5,1)]:
 sources=[]
 for q in Q:
  if not q:continue
  od=max(map(sum,q.monoms()))
  for k in range(maxodd-od+1):
   if(k+od)%2!=parity:continue
   for inds in combinations_with_replacement(range(4),k):
    pp=q
    for j in inds:pp*=rv[j]
    sources.append(pp)
 mons=sorted({m for q in sources+[target]for m in q.monoms()})
 def row(q):
  vals=[s.QQ.to_sympy(q.get(m,R.domain.zero))for m in mons];return [int(c.p)*pow(int(c.q)%1009,-1,1009)%1009 for c in vals]
 M=nmod_mat([row(q)for q in sources],1009);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=row(target);rem=nmod_mat([td],1009)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],1009)*E;print('NEW_MODULE_SMALL_SPAN',kind,not any(rem[0,j]for j in range(rem.ncols())),'SHAPE',len(sources),len(mons),'RANK',rank,flush=True)
