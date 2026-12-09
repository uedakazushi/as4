from pathlib import Path
import json,time,itertools,sys
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,p,q,h=s.symbols('x p q h',real=True);data=json.loads(Path('work/2816_recovered_weak_plane.json').read_text());assert all('failure_order'not in c for c in data['plane_data']);values=[]
for item in data['plane_data']:
 A,B,C=[s.sympify(v,locals={'x':x})for v in item['coefficients']];values.append(s.cancel(A*p+B*q+C))
values +=[p,q,s.Integer(1),s.Integer(0)];xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(v):v for v in params}).subs({xx:x,yy:1,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);ctx=fmpq_mpoly_ctx.get(('x','p','q'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):
 pp=s.Poly(s.cancel(co),x,p,q,domain=s.QQ);v=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][j]=v;C[j][i]=-v
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
def expr(v):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in v.to_dict().items()},(x,p,q),domain=s.QQ).as_expr()
P=expr(pf(tuple(range(6))));border=[expr(pf(tuple(range(6))+pair))for pair in itertools.combinations(range(6,12),2)];print('ORIGINAL_KNOWN_PLANE_PF_READY',time.monotonic()-start,flush=True);K=s.QQ.frac_field(x);GB=s.groebner(border+[h*P-1],h,p,q,order='grevlex',domain=K);print('EXACT_ORIGINAL_PLANE_FAMILY_GB',[str(g.as_expr())for g in GB.polys],time.monotonic()-start,flush=True)
Lex=s.groebner([g.as_expr()for g in GB.polys],h,p,q,order='lex',domain=K);print('EXACT_ORIGINAL_PLANE_FAMILY_LEX',[str(g.as_expr())for g in Lex.polys],time.monotonic()-start,flush=True)
out={'status':'EXACT_ORIGINAL_WEAK_PLANE_FAMILY_OVER_QQ_X','scope':'Explicit constructed y=1 family inside original u11zero candidate chart; no original full candidate completeness or generic-growth claim.','compact_u':list(map(str,values)),'original_P':str(P),'original_border_Pfaffians':list(map(str,border)),'GB':[str(g.as_expr())for g in GB.polys],'lex':[str(g.as_expr())for g in Lex.polys],'seconds':time.monotonic()-start};Path('work/2817_weak_plane_family.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_WEAK_PLANE_FAMILY_VERIFIED',time.monotonic()-start,flush=True)
