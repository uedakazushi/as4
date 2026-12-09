import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from apolar_quadratic_cover_filtration import QuadraticFunctionField
r,t,u,z=s.symbols('r s u z');T=s.Symbol('T');loc={str(q):q for q in(r,t,u,z)};rec=json.loads(Path('work/1316_lambda3_conditional_flag010_ratio_cover_report.json').read_text());quad=s.sympify(rec['basis'][1],locals=loc);K=s.QQ.frac_field(r,t);Q=s.Poly(quad,z,domain=K);assert Q.LC()==1;B=s.factor(Q.coeff_monomial(z));C=s.factor(Q.coeff_monomial(1));zexpr=s.factor((-B+(r+1)*T/(4*t*(r-t-1)))/2);uexpr=s.factor((4*t*zexpr+r+t)/(2*t*(r+1)*(r-t)));F=QuadraticFunctionField(s.Poly(T*T-(r*r-t*t+1),T,domain=K));zf=F.from_sympy(zexpr);uf=F.from_sympy(uexpr);formula=s.sympify(rec['A_squared_formula'],locals=loc);num,den=formula.as_numer_denom()
def evaluate(p):
 poly=s.Poly(p,u,z,domain=K);ans=F.zero
 for (a,b),c in poly.terms():ans+=F.from_sympy(c)*uf**a*zf**b
 return ans
AA=evaluate(num)/evaluate(den);ans=s.factor(F.to_sympy(AA));print('z=c/a',zexpr,'u=b/a',uexpr,'A=a²',ans,flush=True);report={'scope':'ConditionalAaxisnonzero,linearflag010,genericlowparameters;notglobalcoverage.','low_cover':'T^2=r^2-s^2+1','c_over_a':str(zexpr),'b_over_a':str(uexpr),'a_squared':str(ans),'ratio_polynomial_B':str(B),'ratio_polynomial_C':str(C)};Path('work/1317_lambda3_conditional_flag010_explicit_cover_report.json').write_text(json.dumps(report,indent=2)+'\n')
