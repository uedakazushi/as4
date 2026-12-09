import json,time
from pathlib import Path
import sympy as S
from flint import fmpq_mat
st=time.monotonic();D=json.load(open('work/3621_conic_pencil_factorization.json'));h,y,t,z=S.symbols('hh y t z');C=next(S.sympify(v['polynomial'])for v in D['factors']if v['degrees'][-1]==3)
for H,Y in [(1,1),(2,0),(1,2)]:
 f=S.Poly(C.subs({h:H,y:Y}),t,z);cont,primitive=f.primitive();f=primitive.as_expr();m=S.degree(f,t);n=S.degree(f,z);ft=S.diff(f,t);fz=S.diff(f,z);polys=[]
 for i in range(m):
  for j in range(n+1):
   g=t**i*z**j;polys.append(S.Poly(f*S.diff(g,z)-g*fz,t,z))
 for i in range(m+1):
  for j in range(n):
   g=t**i*z**j;polys.append(S.Poly(-f*S.diff(g,t)+g*ft,t,z))
 mons=sorted(set(k for p in polys for k,c in p.terms()));W=fmpq_mat([[int(p.coeff_monomial(k))for p in polys]for k in mons]);rank=W.rank();rep={'specialization_h_y':[H,Y],'polynomial':str(f),'degree':[int(m),int(n)],'rows':len(mons),'columns':len(polys),'QQ_rank':rank,'kernel_dimension':len(polys)-rank,'gcd_partial_derivatives':str(S.gcd(S.Poly(f,t,z),S.gcd(S.Poly(ft,t,z),S.Poly(fz,t,z)))),'seconds':time.monotonic()-st,'scope':'If squarefree and closed-logarithmic-form kernel dimension1, absolute reducibility impossible: each distinct factor contributes independent log derivative.'};print(rep,flush=True);Path('work/3622_pencil_absolute_rank_h'+str(H)+'y'+str(Y)+'.json').write_text(json.dumps(rep,indent=2)+'\n')
