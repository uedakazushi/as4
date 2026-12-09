from pathlib import Path
import json,time,itertools,sys
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,y,p,q=s.symbols('x y p q',real=True)
values=[x*(1-p)/y,p+2*q/y-2,p/y+q/y**2-1/y,-p/y**2-q/y**3+1/y**2,p/2,(x*y-1)*(p/y+q/y**2)+1/y,p/y+q/y**2+(x*y-1)/y,y*p+2*q,p,q,s.Integer(1),s.Integer(0)]
u,w=s.symbols('u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(t):t for t in params}).subs({u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);ctx=fmpq_mpoly_ctx.get(('x','y','p','q'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):
 pp=s.Poly(s.cancel(2*y**3*co),x,y,p,q,domain=s.QQ);v=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][j]=v;C[j][i]=-v
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
def expr(v):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in v.to_dict().items()},(x,y,p,q),domain=s.QQ).as_expr()
P=s.factor(expr(pf(tuple(range(6))))/(2*y**3)**3);border=[s.factor(expr(pf(tuple(range(6))+pair))/(2*y**3)**4)for pair in itertools.combinations(range(6,12),2)];print('EXACT_GLOBAL_CONSTRUCTED_PLANE_ORIGINAL_PF',time.monotonic()-start,flush=True)
for j,co in enumerate(border):print('PF',j,s.factor(co),flush=True)
K=s.QQ.frac_field(x,y);h=s.Symbol('h');print('EXACT_ORIGINAL_P',s.factor(P),flush=True);GB=s.groebner([co.as_numer_denom()[0]for co in border]+[h*P.as_numer_denom()[0]-1],h,p,q,domain=K,order='grevlex');print('QQ_X_Y_GLOBAL_PLANE_SAT_GB',[str(g.as_expr())for g in GB.polys],time.monotonic()-start,flush=True)
out={'status':'CONSTRUCTED_GLOBAL_PLANE_SATURATED_ORIGINAL_IDEAL','u':list(map(str,values)),'P':str(P),'original_border_Pfaffians':list(map(str,border)),'GB':[str(g.as_expr())for g in GB.polys],'seconds':time.monotonic()-start};Path('work/2824_global_weak_plane_saturated.json').write_text(json.dumps(out,indent=2)+'\n')
