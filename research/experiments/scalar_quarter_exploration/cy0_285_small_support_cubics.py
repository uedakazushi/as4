import json,itertools,sympy as s,time
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));out=[]
for rec in src['all10_support_charts']:
 if rec['case'] not in ['edge','adjacent','triangle','star']:continue
 B=s.Matrix(rec['B']);t=sorted(B.free_symbols,key=lambda v:int(str(v)[1:]));D=s.diag(*([1]*5+[-s.I]*6));C=D*B*D;units=[]
 for v in t:
  co=[q for q in C.diff(v) if q];unit=s.I if any(s.im(q)!=0 for q in co) else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
 C=C.subs({v:v/u for v,u in zip(t,units)},simultaneous=True).applyfunc(s.expand);rr,*_=ring(t,s.QQ);BB=[[rr.from_expr(q) for q in row] for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),rr.zero)
 rad=[(-1)**j*pf(tuple(k for k in range(5) if k!=j))for j in range(5)];hh=[sum((rad[j]*BB[j][5+k]for j in range(5)),rr.zero).as_expr()for k in range(6)]
 pp=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];hh=[s.Poly(h,*t).primitive()[1].as_expr()for h in hh];pp=[s.Poly(p,*t).primitive()[1].as_expr()for p in pp if p];print(rec['case'],'vars',len(t),'Pf8',len(pp),'H',list(map(lambda h:str(s.factor(h)),hh)),flush=True)
 record={'case':rec['case'],'variables':list(map(str,t)),'units':list(map(str,units)),'C':C.tolist(),'H':list(map(str,hh)),'pf8':list(map(str,pp))};out.append(record)
 lines=['ring r=0,('+','.join(map(str,t))+'),dp;','short=0;','ideal I='+','.join(str(p).replace('**','^')for p in pp)+';','ideal H='+','.join(str(p).replace('**','^')for p in hh)+';','print("'+rec['case']+'_READY");']
 Path('work/285_'+rec['case']+'_data.sing').write_text('\n'.join(lines)+'\n')
Path('work/285_small_support_cubics.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
