import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
h=s.Symbol('h');v=s.symbols('v:15');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc={str(x):x for x in v};loc['h']=h;lex=s.sympify('['+Path('work/1228_lambda3_QQ_low23_lex_basis.txt').read_text().replace('^','**')+']',locals=loc);D=build_model(False,'simple3_lambda3');rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());L=-s.Rational(1,74649600)+s.I*s.Rational(1,99532800)
def reduce2(expr):
 p=s.Poly(s.expand(expr),h,domain=s.QQ_I);rem=s.Poly(0,h,domain=s.QQ_I)
 for (degree,),co in p.terms():rem+=s.Poly(co*L**(degree//2)*h**(degree%2),h,domain=s.QQ_I)
 return s.expand(rem.as_expr())
su={v[0]:s.Integer(1),v[1]:s.Integer(2),v[6]:s.Integer(3)}
for var in odd:
 p=next(p for p in lex[1:]if p.has(var));co=s.diff(p,var);assert not co.free_symbols;value=reduce2(-(p-co*var)/co);assert s.expand(value).coeff(h,0)==0;su[var]=value
for name,pp in rec['high_solutions'].items():su[loc[name]]=reduce2(s.sympify(pp,locals=loc).subs(su,simultaneous=True))
for pp in rec['constraints']:
 assert reduce2(s.sympify(pp,locals=loc).subs(su,simultaneous=True))==0
print('CANDIDATE',[(str(var),str(su[var]))for var in v],flush=True);C=D['matrix'].subs(su).applyfunc(s.expand);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;trans=s.zeros(16,6)
for j in range(6):
 for a,b in product(range(4),repeat=2):
  p=s.expand(R[4*a+b,j]);wordd=int(a==3)+int(b==3);colpar=int(j>=3);power=(wordd+colpar)%2;co=p.coeff(h,power);assert s.expand(p-co*h**power)==0;exponent=power-wordd-colpar;assert exponent%2==0;trans[4*a+b,j]=s.expand(co*L**(exponent//2))
relations=[[(a,b,K.from_sympy(trans[4*a+b,j]))for a,b in product(range(4),repeat=2)if trans[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);print('LAMBDA3_LOW23_QUADRATIC_COMPONENT_GROWTH',dims,flush=True);Path('work/1231_lambda3_QQ_low23_quadratic_growth_report.json').write_text(json.dumps({'L':str(L),'v_coordinates':{str(q):str(p)for q,p in su.items()},'QQI_transformed_relations':[[str(co)for co in row]for row in trans.tolist()],'dims':dims,'stages':stages,'scope':'OneQQIquadraticcomponentofspeciallow(1,2,3);notallparameters'},indent=2)+'\n')
