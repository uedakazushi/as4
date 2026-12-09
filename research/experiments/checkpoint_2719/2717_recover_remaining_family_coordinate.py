"""Recover u0 exactly from the original Pfaffians after rational proposals for the other coordinates."""
import sys,json,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x=s.Symbol('x',real=True);U=s.Symbol('U0',real=True);xx,yy,uu,ww=s.symbols('x y u w',real=True);params=[xx,yy,uu,ww];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:x,yy:(x*x-1)/4,uu:1,ww:0})for c in row]for row in chart['polynomial_kernel']]);old=json.loads(Path('work/2716_fixed_r_polynomial_lift.json').read_text());values=[U]+[s.sympify(c,locals={'x':x})for c in old['u'][1:]];D=s.lcm([s.denom(c)for c in values]);curve=N*s.Matrix(values)*D;ctx=fmpq_mpoly_ctx.get(('U0','x'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for value,(i,j)in zip(curve,PAIRS):
 pp=s.Poly(s.cancel(value),U,x,domain=s.QQ);C[i][j]=ctx.from_dict({mon:fmpq(str(co))for mon,co in pp.terms()});C[j][i]=-C[i][j]
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
K=s.QQ.frac_field(x)
def uni(p):return s.Poly(sum((s.Rational(str(co))*U**int(mon[0])*x**int(mon[1])for mon,co in p.to_dict().items()),s.Integer(0)),U,domain=K)
polys=[uni(pf(tuple(range(6))+pair))for pair in itertools.combinations(range(6,12),2)];G=None
for p in polys:
 if not p.is_zero:G=p if G is None else G.gcd(p)
print('ORIGINAL_FAMILY_LAST_COORDINATE_GCD_DEGREE',G.degree()if G is not None else 'allzero',flush=True)
assert G is not None and G.degree()==1
values[0]=s.cancel(-G.nth(0)/G.nth(1));assert all(s.cancel(p.as_expr().subs(U,values[0]))==0 for p in polys)
actualP=s.cancel(uni(pf(tuple(range(6)))).as_expr().subs(U,values[0])/D**3);assert actualP
family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.json').read_text());r=s.Symbol('r',real=True);assert s.Matrix([s.cancel(v.subs(x,0))for v in values])==s.Matrix([s.cancel(s.sympify(v,locals={'r':r}).subs(r,-1))for v in family['u']])
Path('work/2717_actual_simultaneous_curve_family.json').write_text(json.dumps({'status':'ACTUAL_ORIGINAL_ALL15PF_RATIONAL_FAMILY_ALIGNED_WITH_PROVED_AS_POINT','projection_x':'x','projection_y':'(x²-1)/4','u':list(map(str,values)),'actual_P':str(s.factor(actualP)),'full_original_Pfaffians_verified':15,'proved_AS_specialization':'x0 equals B_r=-1 in all12 original compact coordinates','seconds':time.monotonic()-start,'scope':'Actual rational candidate family; generic AS proof still requires written finite-flat-dual/bar-complex argument. No all-closed AS or coverage claim.'},indent=2)+'\n');print('ACTUAL_SIMULTANEOUS_RATIONAL_CURVE_FAMILY_PASS','P',s.factor(actualP),'seconds',time.monotonic()-start,flush=True);print('u0',s.factor(values[0]),flush=True)
