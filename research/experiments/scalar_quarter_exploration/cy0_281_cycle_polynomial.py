import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));rec=next(r for r in j['all10_support_charts']if r['case']=='cycle');B=s.Matrix(rec['B']);t=s.symbols('t:7');x=s.Symbol('x');sub={t[2]:(2*x-1)*t[2],t[5]:x*t[5],t[6]:x*t[6]};B=B.subs(sub,simultaneous=True).applyfunc(s.cancel);assert all(not s.denom(e).free_symbols for e in B)
a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d-x*a*b,b*c-a*b,b*d,c*d-a*b]),*K)
for v in t:
 D=B.diff(v);F=Z*D*Z.T;assert cyclic(s.Matrix(list(F)),s.I).applyfunc(s.expand)==s.zeros(256,1)
recover=[B[0,1]/4,B[0,2]/4,-B[1,2]/4,B[1,4]/4,B[2,3]/4,-B[2,4]/(4*x),B[1,3]/4];assert list(map(s.cancel,recover))==list(t)
Path('work/281_cycle_polynomial_B.json').write_text(json.dumps({'B':B.tolist(),'basis_independent_for':'x!=0, recovered directly from seven SS entries','old_coefficient_substitution':{str(k):str(v)for k,v in sub.items()}},indent=2,default=str)+'\n')
start=time.monotonic();domain=s.QQ_I.frac_field(x);rr,*vv=ring(t,domain);BB=[[rr.from_expr(v)for v in row]for row in B.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
pp=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];print('poly pf_done',time.monotonic()-start,flush=True)
Path('work/281_cycle_polynomial_pf.json').write_text(json.dumps({'B':B.tolist(),'pf8':list(map(str,pp))},indent=2,default=str)+'\n')
G=s.groebner([p for p in pp if p],*t,domain=domain);print('GB seconds',time.monotonic()-start,len(G),flush=True)
for p in G:print(s.factor(p),flush=True)
Path('work/281_cycle_polynomial_gb.json').write_text(json.dumps({'B':B.tolist(),'pf8':list(map(str,pp)),'GB':list(map(str,G))},indent=2,default=str)+'\n')
