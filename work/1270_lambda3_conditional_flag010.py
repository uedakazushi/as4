from pathlib import Path
from itertools import combinations
import sympy as s,json
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,t,a,b,c=s.symbols('r s a b c');loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());axis={v[0]:1,v[1]:r,v[6]:t,v[4]:2*v[5]+a,v[7]:-v[2],v[8]:2*v[10],v[9]:v[10]+v[13]+v[5]+a/4};p13=-a/4-(r-t)*b/2;p3=r*(a+2*p13+2*c)/(t+1);p10=-(a*(r-2*t+3)+4*(r+1)*p13+4*(r-2*t+1)*c)/(4*(r+1));flag={v[2]:b,v[5]:c,v[13]:p13,v[3]:p3,v[10]:p10};polys=[s.cancel(s.sympify(p,locals=loc).subs(axis,simultaneous=True).subs(flag,simultaneous=True))for p in rec['constraints']];mons=[a*a,a*b,a*c,b*b,b*c,c*c];rows=[];K=s.QQ.frac_field(r,t)
for p in polys:
 pp=s.Poly(p,a,b,c,domain=K);row=[pp.coeff_monomial(m)for m in mons]+[pp.coeff_monomial(1)];assert s.cancel(p-sum(co*m for co,m in zip(row,mons+[1])))==0;rows.append(row)
M=s.Matrix(rows);print('FLAG010_NUMERIC_RANKS',[(rs,M.subs({r:rs[0],t:rs[1]}).rank())for rs in((2,3),(2,4),(3,5))],flush=True);D=DM.from_Matrix(M).convert_to(K);E,piv=D.rref();EE=E.to_Matrix();print('FLAG010_GENERIC_RANK',len(piv),'PIVOTS',piv,flush=True);report={'scope':'ConditionalaxisAactive andlinearflag010;genericlowparametersr,s,denominatorsnotyetboundary-covered.','p13':str(p13),'p3':str(p3),'p10':str(p10),'rref_rank':len(piv),'rref_pivots':piv,'quadratic_monomials':list(map(str,mons)),'rref':[[str(q)for q in row]for row in EE.tolist()if any(row)]}
if 6 not in piv and len(piv)==5:
 free=next(j for j in range(6)if j not in piv);u=s.Symbol('u');sol=[None]*6;sol[free]=u
 for j,p in enumerate(piv):sol[p]=s.cancel(-EE[j,free]*u-EE[j,6])
 S=s.Matrix([[sol[0],sol[1],sol[2]],[sol[1],sol[3],sol[4]],[sol[2],sol[4],sol[5]]]);gcd=None;minorpolys=[]
 for rr in combinations(range(3),2):
  for cc in combinations(range(3),2):
   q=s.Poly(s.cancel(S.extract(rr,cc).det()),u,domain=K)
   if q.is_zero:continue
   minorpolys.append(q);gcd=q.monic()if gcd is None else s.gcd(gcd,q).monic()
 print('FLAG010_VERONESE_GCD',s.factor(gcd.as_expr()),flush=True);assert all(p.rem(gcd).is_zero for p in minorpolys);report.update({'free_monomial':str(mons[free]),'quadratic_monomial_solution':list(map(str,sol)),'rank_one_parameter_polynomial':str(s.factor(gcd.as_expr()))})
Path('work/1270_lambda3_conditional_flag010_report.json').write_text(json.dumps(report,indent=2)+'\n')
