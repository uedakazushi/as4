import json,itertools,time,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
x,y=s.symbols('x y');charts=json.load(open('work/284_six_charts.json'));out=[]
for xv,yv in [(2,3),(2,-1),(2,2),(1,2),(-1,1),(1,1)]:
 start=time.monotonic();chart=charts[2 if (xv,yv)==(1,1)else 1 if yv==1 else 0];fv=list(map(s.sympify,chart['free_variables']));t=s.symbols('t:'+str(len(fv)));B=s.Matrix(chart['B11']).subs({x:xv,y:yv}).subs(dict(zip(fv,t)),simultaneous=True).applyfunc(s.expand);rr,*_=ring(t,s.QQ_I);BB=[[rr.from_expr(q)for q in row]for row in B.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 pp=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((rad[j]*BB[j][5+k]for j in range(5)),rr.zero).as_expr()for k in range(6)];targets=[s.expand(v*h)for h in hh for v in t]
 units=[s.I if any(s.im(c)!=0 for c in s.Poly(q,*t).coeffs())else s.S.One for q in pp];pol=[s.Poly(s.expand(q/u),*t,domain=s.QQ)for q,u in zip(pp,units)]+[s.Poly(s.expand(q/s.I),*t,domain=s.QQ)for q in targets];mons=sorted(set(m for q in pol for m in q.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
 for col,q in enumerate(pol):
  for mon,c in q.terms():
   if c:data.setdefault(mi[mon],{})[col]=s.QQ.from_sympy(c)
 L=DomainMatrix(data,(len(mons),len(pol)),s.QQ);R,piv=L.rref();R=R.to_Matrix();extra=[row for row,k in enumerate(piv)if k>=165];ann=[[all(R[row,165+j*len(t)+k]==0 for row in extra)for k in range(len(t))]for j in range(6)];vanish=[s.expand(h.subs({v:0 for v,ok in zip(t,aa)if ok}))==0 for h,aa in zip(hh,ann)]
 branchinfo=[]
 for j,h in enumerate(hh):
  Q=R.extract(extra,range(165+j*len(t),165+(j+1)*len(t)));basisrows=list(Q.T.rref()[1]);E=Q[basisrows,:];udim=E.rows;uv=s.symbols('u:'+str(udim));su=dict(zip(t,E.T*s.Matrix(uv)))if udim else dict.fromkeys(t,0);H=s.expand(h.subs(su,simultaneous=True));record={'cubic':j,'annihilator_dimension':len(t)-udim,'necessary_coefficient_space_basis':E.tolist(),'restricted_cubic':str(H),'restricted_cubic_identically_zero':H==0}
  if H!=0 and udim<=4:
   GP=s.groebner([s.expand(q.subs(su,simultaneous=True))for q in pp],*uv,extension=s.I);record['restricted_pf8_GB']=list(map(str,GP));record['restricted_cubic_square_membership']=GP.reduce(s.expand(H*H))[1]==0
  branchinfo.append(record)
 print('full_ann',xv,yv,[(r['annihilator_dimension'],r['restricted_cubic_identically_zero'],r.get('restricted_cubic_square_membership'))for r in branchinfo],flush=True)
 print('x,y',xv,yv,'seconds',time.monotonic()-start,'vars',len(t),'pf_rank',len(piv)-len(extra),'aug_rank',len(piv),'ann',[sum(v)for v in ann],'restriction_zero',vanish,flush=True)
 out.append({'x':xv,'y':yv,'free_variables':list(map(str,fv)),'pf4_span_rank':len(piv)-len(extra),'augmented_rank':len(piv),'full_annihilator_branches':branchinfo,'coordinate_annihilators':ann,'restriction_vanishes':vanish,'B':B.tolist(),'six_cubics':list(map(str,hh)),'pf8':list(map(str,pp))});Path('work/284_six_annihilator_branches.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
