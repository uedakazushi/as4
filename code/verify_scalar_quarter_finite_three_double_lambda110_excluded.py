"""Exclude the final double+simple complement by exact modular elimination.

The reconstructed reduced equations are used only after their explicit powers
are certified in the original rational ideals. No finite-field existence or
radical computation is assumed in this verifier.
"""
import json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_modular_cas import replay_modular
from exact_multivariate_hilbert import hilbert
from exact_gaussian_univariate import GaussianUnivariateField
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_lambda110');base=D['ring'];v=D['variables'];sv=D['symbols'];Z=D['frame'];h=s.Symbol('h');front=square_growth_front(D);assert list(map(str,front['forms']))==['v1','v2','2*v13 + v7','-2*v13 + v9'];reports=[];necessary=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_double_lambda110_necessary.json').read_text());local={str(q):q for q in(*sv,h)}
def fmt(pol):
 if hasattr(pol,'ring'):return str(pol).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pol,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,unit,targets=(),modular=False,timeout=30):
 subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pol):
  for j,co in subs.items():pol=pol.compose(v[j],co)
  return pol
 eq={}
 for pol in D['generators']:
  q=sub(pol)
  if q:q=q.monic();eq[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);actual=[]
 for pol in targets:
  pol=s.sympify(pol)
  for j,co in su.items():pol=pol.subs(sv[j],co)
  pol=s.expand(pol)
  if pol!=0:actual.append(pol)
 variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script=('LIB "modstd.lib";'if modular else '')+'ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(q)for q in eq.values())+',h*('+fmt(pf)+')-1;\nideal G='+('modGB("slimgb",J,1)'if modular else 'slimgb(J)')+';'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit expected");}'
 else:
  script+='if(reduce(poly(1),G)!=1){ERROR("Proper control");}ideal T='+','.join(fmt(q)for q in actual)+';ideal REDT=reduce(T,G);for(int j=1;j<=ncols(REDT);j++){if(REDT[j]!=0){ERROR("Necessary power");}}'
 script+='ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Original");}}print("DOUBLE_LAMBDA110_EXACT_PASS");quit;\n';kwargs={'subdir':'finite_three_double_lambda110_elimination','marker':'DOUBLE_LAMBDA110_EXACT_PASS','timeout':timeout};report=(replay_modular if modular else replay)(script,name,**kwargs);report.update({'unit':unit,'modular_exactness':1 if modular else None,'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_power_targets':list(map(str,actual))});reports.append(report)
# Entire nonzero-v1 region:torus characters normalize its first off-weight coordinate.
off=(0,3,4,5,14,8)
for k,j in enumerate(off):
 assert abs(s.Matrix.hstack(s.Matrix(D['weights'][1]),s.Matrix(D['weights'][j])).det())==4
 su={1:1,**{q:0 for q in off[:k]},j:1};name='off'+str(j)
 TT=[s.sympify(q['target'],locals=local)**q['power']for q in necessary.get(name,[])];chart(name,su,j not in(0,3),TT,modular=j in(0,3,4),timeout=180 if j==0 else 120)
chart('single_weight',{1:1,**{j:0 for j in off}},True)
# Other three Kab fronts:two units and one finite pair of bad families.
chart('front1',front['cases'][1]['substitutions'],True);chart('front3',front['cases'][3]['substitutions'],True)
su=front['cases'][2]['substitutions'];chart('front2_radical',su,False,[sv[j]**2 for j in(8,10,12)])
chart('front2_reduced',su|{8:0,10:0,12:0},False,[sv[j]for j in(0,3,6,11)]+[sv[9]-4*sv[13]+1,8*sv[13]**2-4*sv[13]+1,sv[5]*h-2*sv[13],sv[13]*sv[4]-(2*sv[13]-1)*sv[5]])
# All three cubic-rank families are polynomial after clearing nonzero denominators.
def cubic_bound(values,K,label,expected):
 C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();r=len(piv);assert r==expected;assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(r)),list(range(64)))).is_zero_matrix;return {'case':label,'generic_cubic_rank':r,'all_specializations_A3_at_least':64-r}
bad=[];A,B=s.symbols('A B')
for sig in(1,-1):
 n=(1+sig*s.I)/4;vals={4:2*sig*s.I*A,5:A,7:1-2*n,9:sig*s.I,13:n,14:B};bad.append(cubic_bound(vals,s.QQ_I.frac_field(A,B),'front2_'+str(sig),43))
 vals={1:1,2:sig,3:1,4:1,5:s.Rational(1,2),7:-2*sig,9:2*sig,11:4,12:-2,13:sig};bad.append(cubic_bound(vals,s.QQ_I,'off3_'+str(sig),42))
 vals={0:1,1:1,2:sig,3:A,4:A,5:A/2,7:-2*sig,9:2*sig,11:4,12:-2,13:sig,14:-2};bad.append(cubic_bound(vals,s.QQ_I.frac_field(A),'exception_line_'+str(sig),42))
 vals={0:1,1:1,2:-2*sig,3:-sig,4:sig,5:s.Rational(sig,2),7:2*sig,8:sig,11:3,12:-2,14:-2};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);assert C[:6,:6].det()==4;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,4);assert dims==[1,4,10,20,37];bad.append({'case':'isolated_'+str(sig),'dimensions':dims,'stages':stages})
x=s.Symbol('x');values={0:1,1:1,2:1/x,3:(3*x*x-1)/(2*x*(x*x-1)),4:x*(3-x*x)/(2*(x*x-1)),5:x*(3-x*x)/(4*(x*x-1)),6:1-x*x,7:-2*x,9:(3*x*x-1)/x,10:-(x*x-1)**2/(2*x),11:4,12:-(3*x**4+1)/(2*x*x),13:x,14:(x**4-8*x*x-1)/(4*x*x)};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.cancel);pf=s.factor(D['pfaffian'].as_expr().subs({var:values.get(j,0)for j,var in enumerate(sv)}));assert s.cancel(pf-(x*x+1)**4/(2*x**3*(x*x-1)))==0;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);cleared=(4*x*x*(x*x-1)*R).applyfunc(s.cancel).applyfunc(s.expand);assert all(q.is_polynomial(x)for q in cleared);K=GaussianUnivariateField(x);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);assert dims==[1,4,10,20,35,57]
certificate={'status':'PASS','scope':'Entire scalar +/-iI c0 double3_lambda110 excluded;last double+simple projection completed.','exact_primitive_replays':reports,'necessary_equation_source':'Only explicit QQ powers are proved;finite-field reconstruction andradical algorithms are not assumptions.','cubic_and_isolated_exclusions':bad,'curve':{'coordinates':{str(j):str(co)for j,co in values.items()},'domain':'x*(x²-1)*(x²+1) !=0','pfaffian':str(pf),'function_field_dimensions':dims,'exact_stages':stages,'all_specializations':'Clear4*x²*(x²-1) fromR;thefull degree5 relationmatrix ispolynomial.Itsgeneric rankupperbound applies everywhere,henceA5>=57atall admissiblevalues.'},'limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_lambda110_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:entire finaldoublecomplement excluded,exactmodularQQ powers,allcurves/lines/points/growth')
