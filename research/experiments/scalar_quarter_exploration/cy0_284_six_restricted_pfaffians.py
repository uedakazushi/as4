import json,itertools,time,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
out=[]
for rec in json.load(open('work/284_six_linear_annihilator_spaces.json')):
 B=s.Matrix(rec['B']);t=s.symbols('t:'+str(len(rec['free_variables'])));parts=[B.diff(v)for v in t];branches=[]
 for branch in rec['full_annihilator_branches']:
  E=s.Matrix(branch['necessary_coefficient_space_basis']);E=E.rref()[0];r=E.rows
  if branch['restricted_cubic_identically_zero']or r>4:branches.append(branch);continue
  start=time.monotonic();u=s.symbols('u:'+str(r));sub=dict(zip(t,E.T*s.Matrix(u)));H=s.factor(s.sympify(rec['six_cubics'][branch['cubic']]).subs(sub,simultaneous=True));C=sum((u[j]*sum((E[j,k]*parts[k]for k in range(len(t))),s.zeros(11))for j in range(r)),s.zeros(11));rr,*_=ring(u,s.QQ_I);BB=[[rr.from_expr(s.expand(v))for v in row]for row in C.tolist()]
  @lru_cache(None)
  def pf(ix):
   if not ix:return rr.one
   return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
  pp=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];G=s.groebner(pp,*u,extension=s.I);ok=G.reduce(s.expand(H*H))[1]==0;print('point',rec['x'],rec['y'],'h',branch['cubic'],'r',r,'seconds',time.monotonic()-start,'GB',len(G),'h_squared_member',ok,flush=True)
  branches.append({**branch,'canonical_space_basis':E.tolist(),'canonical_restricted_cubic':str(H),'restricted_pf8_GB':list(map(str,G)),'restricted_cubic_square_membership':ok})
 out.append({'x':rec['x'],'y':rec['y'],'branches':branches});Path('work/284_six_restricted_pfaffians.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
