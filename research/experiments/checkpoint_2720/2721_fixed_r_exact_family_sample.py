"""Independent exact fixed-r rational family recovery; final full Pfaffians validate every sample."""
import sys,json,time,itertools
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from sympy.series.approximants import approximants
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();at=s.Rational(sys.argv[1]);tag=str(at).replace('-','m').replace('/','_');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);r=s.Symbol('r',real=True);family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.json').read_text());u0=s.Matrix([s.cancel(s.sympify(c,locals={'r':r}).subs(r,at))for c in family['u']]);Ncurve=N.subs(y,(x*x-at*at)/4);degree=max(s.Poly(c,x).degree()for c in Ncurve if c);Ns=[Ncurve.applyfunc(lambda c:s.Poly(c,x).nth(j))for j in range(degree+1)];C0=s.zeros(12)
for c,(i,j)in zip(Ns[0]*u0,PAIRS):C0[i,j]=c;C0[j,i]=-c
@lru_cache(None)
def pf0(ix):
 if not ix:return s.Integer(1)
 return sum(((-1 if j%2==0 else 1)*C0[ix[0],ix[j]]*pf0(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),s.Integer(0))
assert pf0(tuple(range(6)))
indices=[tuple(range(6))+pair for pair in itertools.combinations(range(6,12),2)];J=[]
for ix in indices:
 row=s.zeros(1,12)
 for i in range(8):
  for j in range(i+1,8):row+=(-1)**(i+j+1)*pf0(tuple(ix[k]for k in range(8)if k not in[i,j]))*Ns[0][PAIRS.index((ix[i],ix[j])),:]
 J.append(list(row))
JM=s.Matrix(J).col_join(s.Matrix([[int(k==11)for k in range(12)]]));rows=list(JM.T.rref()[1]);assert len(rows)==12;inverse=JM[rows,:].inv();us=[u0];Cs=[Ns[0]*u0]
for n in range(1,21):
 known=sum((Ns[j]*us[n-j]for j in range(1,min(n,degree)+1)),s.zeros(66,1));Cp=[[fmpq_poly([])for j in range(12)]for i in range(12)]
 for k,(i,j)in enumerate(PAIRS):Cp[i][j]=fmpq_poly([fmpq(str(c[k]))for c in Cs+[known]]);Cp[j][i]=-Cp[i][j]
 @lru_cache(None)
 def pf(ix):
  if not ix:return fmpq_poly([1])
  return sum(((-1 if j%2==0 else 1)*(Cp[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])).truncate(n+1)for j in range(1,len(ix))),fmpq_poly([])).truncate(n+1)
 rhs=(-s.Matrix([s.Rational(str(pf(ix)[n]))for ix in indices])).col_join(s.zeros(1,1));un=inverse*rhs[rows,:];assert JM*un==rhs,('JetObstructed',at,n);us.append(un);Cs.append(known+Ns[0]*un)
 if n%5==0:print('EXACT_FIXED_R_JETS',at,n,time.monotonic()-start,flush=True)
U=s.Symbol('U0',real=True);values=[U]+[s.cancel(list(approximants([u[k]for u in us],X=x))[-1])for k in range(1,12)];D=s.lcm([s.denom(c)for c in values]);ctx=fmpq_mpoly_ctx.get(('U0','x'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for c,(i,j)in zip(Ncurve*s.Matrix(values)*D,PAIRS):pp=s.Poly(s.cancel(c),U,x,domain=s.QQ);C[i][j]=ctx.from_dict({mon:fmpq(str(co))for mon,co in pp.terms()});C[j][i]=-C[i][j]
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
K=s.QQ.frac_field(x)
def uni(p):return s.Poly(sum((s.Rational(str(co))*U**int(mon[0])*x**int(mon[1])for mon,co in p.to_dict().items()),s.Integer(0)),U,domain=K)
polys=[uni(pf(ix))for ix in indices];G=None
for p in polys:
 if not p.is_zero:G=p if G is None else G.gcd(p)
assert G is not None and G.degree()==1;values[0]=s.cancel(-G.nth(0)/G.nth(1));assert all(s.cancel(p.as_expr().subs(U,values[0]))==0 for p in polys);assert s.Matrix([c.subs(x,0)for c in values])==u0;P=s.factor(s.cancel(uni(pf(tuple(range(6)))).as_expr().subs(U,values[0])/D**3));assert P
Path('work/2721_exact_family_r_'+tag+'.json').write_text(json.dumps({'status':'ACTUAL_ORIGINAL_ALL15PF_RATIONAL_FIXED_R_FAMILY','r':str(at),'projection_y':'(x²-r²)/4','u':list(map(str,values)),'P':str(P),'seconds':time.monotonic()-start},indent=2)+'\n');print('ACTUAL_ALL_X_FIXED_R_FAMILY_PASS',at,P,time.monotonic()-start,flush=True)
