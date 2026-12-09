import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));B=s.Matrix(next(r['B']for r in j['all10_support_charts']if r['case']=='five'));t=s.symbols('t:7');x=s.Symbol('x');sub={t[2]:(x-2)*t[2],t[3]:x*t[3],t[5]:(x-1)*t[5]-t[1],t[6]:(x-1)*t[6]-t[3]};B=B.subs(sub,simultaneous=True).applyfunc(s.cancel);assert all(not s.denom(e).free_symbols for e in B)
a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-x*a*b,c*d]),*K)
for v in t:assert cyclic(s.Matrix(list(Z*B.diff(v)*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
recover=[B[0,1]/4,-B[0,4]/4,-B[1,2]/(4*x),B[1,4]/(4*x),B[2,3]/4,B[0,2]/(4*x),B[1,3]/(4*x)];assert list(map(s.cancel,recover))==list(t)
Path('work/283_five_polynomial_B.json').write_text(json.dumps({'B':B.tolist(),'old_coefficient_substitution':{str(k):str(v)for k,v in sub.items()},'global_full_kernel_basis':'all x!=0 including x=1,2; seven SS entries recover all coefficients'},indent=2,default=str)+'\n')
start=time.monotonic();rr,*vv=ring(t,s.QQ_I.frac_field(x));BB=[[rr.from_expr(v)for v in row]for row in B.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
pp=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];print('pf_done',time.monotonic()-start,flush=True);Path('work/283_five_polynomial_pf.json').write_text(json.dumps({'B':B.tolist(),'pf8':list(map(str,pp))},indent=2,default=str)+'\n');out=[]
for val in[1,2,3,-1]:
 start=time.monotonic();G=s.groebner([s.expand(p.subs(x,val))for p in pp],*t,extension=s.I);print('x',val,'seconds',time.monotonic()-start,'GB',len(G),'degrees',sorted(set(s.Poly(p,*t).total_degree()for p in G)),flush=True);out.append({'x':val,'GB':list(map(str,G))});Path('work/283_five_samples.json').write_text(json.dumps(out,indent=2)+'\n')
