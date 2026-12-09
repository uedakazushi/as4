import json,time,itertools,sys
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];literal=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());ch=next(c for c in literal['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);z,t,h=s.symbols('z t h');values=[z,-5*t/4-s.Rational(3,2),t/4-2,t/2-s.Rational(1,2),s.Rational(1,4)-t/8,t,t-s.Rational(5,2),7*t/4-s.Rational(5,2),3*t/4+s.Rational(1,2),t-s.Rational(3,2),t,1];ctx=fmpq_mpoly_ctx.get(('z','t'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):
 p=s.Poly(co,z,t,domain=s.QQ);cc=ctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()});C[i][j]=cc;C[j][i]=-cc
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]
def expr(p):return s.Poly.from_dict({mon:s.Rational(str(co))for mon,co in p.to_dict().items()},(z,t),domain=s.QQ).as_expr()
pp=expr(P);eq=[expr(p)for p in border if p]+[h*pp-1];print('TWO_COORDINATE_ORIGINAL_PF_READY',len(eq),time.monotonic()-start,flush=True);GG=s.groebner(eq,h,z,t,order='grevlex',domain=s.QQ);print('STRICT_QQ_TWO_COORDINATE_GB',[str(p.as_expr())for p in GG.polys],time.monotonic()-start,flush=True)
model=[t*t-2*t+4,8*z+9*t+14,21*h-2*t+6];assert all(GG.reduce(p)[1]==0 for p in model);MG=s.groebner(model,h,z,t,order='grevlex',domain=s.QQ);assert all(MG.reduce(p)[1]==0 for p in eq);out={'status':'PASS_ORIGINAL_REMAINING_TWO_COORDINATES_IDEAL_EQUALITY_QQ','known_linear_values':list(map(str,values)),'original_P':str(pp),'original_border_Pfaffians':list(map(expr,border)),'GB':[str(p.as_expr())for p in GG.polys],'model':list(map(str,model)),'seconds':time.monotonic()-start};out['original_border_Pfaffians']=list(map(str,out['original_border_Pfaffians']));Path('work/2792_remaining_two_coordinates.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ORIGINAL_QQ_TWO_COORDINATE_CLASSIFICATION_CONDITIONAL_ON_NINE_NECESSITIES',time.monotonic()-start,flush=True)
