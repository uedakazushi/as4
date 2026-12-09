import json,itertools,sympy as s,time
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
out=[]
for rec in json.load(open('work/285_small_support_cubics.json')):
 start=time.monotonic();C=s.Matrix(rec['C']);tt=list(map(s.Symbol,rec['variables']));u=s.symbols('u:'+str(len(tt)));pairs=list(itertools.combinations(range(5),2))+[(j,k)for j in range(5)for k in range(5,11)]+list(itertools.combinations(range(5,11),2));A=s.Matrix([C[j,k]for j,k in pairs]).jacobian(tt);rows=list(A.T.rref()[1]);assert len(rows)==len(tt);T=A[rows,:].inv();C=C.subs(dict(zip(tt,T*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);assert [C[pairs[k][0],pairs[k][1]]for k in rows]==list(u)
 rr,*_=ring(u,s.QQ);BB=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 raw=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];r=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((r[j]*BB[j][5+k]for j in range(5)),rr.zero).as_expr()for k in range(6)]
 pp=[s.Poly(p,*u).primitive()[1].as_expr()for p in raw if p];hh=[s.Poly(h,*u).primitive()[1].as_expr()for h in hh];print(rec['case'],'selected',[pairs[k]for k in rows],'seconds',time.monotonic()-start,'Hterms',[len(s.Poly(h,*u).terms())for h in hh],flush=True)
 lines=['ring r=0,('+','.join(map(str,u))+'),dp;','short=0;','ideal I='+','.join(str(p).replace('**','^')for p in pp)+';','ideal H='+','.join(str(p).replace('**','^')for p in hh)+';','print("'+rec['case']+'_ADAPTED_READY");'];Path('work/286_'+rec['case']+'_data.sing').write_text('\n'.join(lines)+'\n')
 out.append({'case':rec['case'],'parameter_map':T.tolist(),'selected_entries':[pairs[k]for k in rows],'variables':list(map(str,u)),'C':C.tolist(),'pf8':list(map(str,pp)),'H':list(map(str,hh))});Path('work/286_adapted_small_supports.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
