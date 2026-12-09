from pathlib import Path
import json,time,itertools,sys
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();xi,eta,p,q=s.symbols('xi eta p q',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(co,locals={'xi':xi,'eta':eta})for co in row]for row in data['canonical_kernel']]);values=s.Matrix([xi*(1-p),p+2*q-2,p+q-1,-p-q+1,p/2,(xi-1)*(p+q)+1,p+q+xi-1,p+2*q,p,q,1,0]);ctx=fmpq_mpoly_ctx.get(('xi','eta','p','q'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*values,PAIRS):
 poly=s.Poly(s.cancel(2*eta*co),xi,eta,p,q,domain=s.QQ);co=ctx.from_dict({m:fmpq(str(c))for m,c in poly.terms()});C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
def expr(co):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in co.to_dict().items()},(xi,eta,p,q),domain=s.QQ).as_expr()
P=s.factor(expr(pf(tuple(range(6))))/(2*eta)**3);border=[s.factor(expr(pf(tuple(range(6))+pair))/(2*eta)**4)for pair in itertools.combinations(range(6,12),2)];print('CANONICAL_ORIGINAL_PLANE_P',P,flush=True)
for j,co in enumerate(border):print('CANONICAL_PLANE_PF',j,co,flush=True)
K0=p*p+4*p*q-2*p+3*q*q-4*q+2;K1=eta*(p+3*q-1)*q*q+1-p-q-xi
Gb=s.groebner([co.as_numer_denom()[0]for co in border],p,q,xi,domain=s.QQ.frac_field(eta),order='grevlex');print('CANONICAL_PLANE_GB',list(map(str,Gb)),time.monotonic()-start,flush=True)
Path('work/2841_canonical_plane_original_pf.json').write_text(json.dumps({'status':'ORIGINAL_CANONICAL_PLANE_PF','P':str(P),'border':list(map(str,border)),'GB':list(map(str,Gb)),'weak_K0':str(K0),'weak_K1':str(K1),'seconds':time.monotonic()-start},indent=2)+'\n')
