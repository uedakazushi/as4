from pathlib import Path
import sympy as s,json,time,itertools,sys
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();v,xi,eta=s.symbols('v xi eta',real=True);eta_expr=4*(v*xi-1)/(v*v+1)**2;data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta}).subs(eta,eta_expr)for c in row]for row in data['canonical_kernel']]);pv=-(v*v-2*v+3)/2;qv=(v*v+1)/2;z=v;values=[xi*(z-pv),pv+2*qv-2*z,pv+qv-z,-pv-qv+z,pv/2,(xi-1)*(pv+qv)+z,pv+qv+(xi-1)*z,pv+2*qv,pv,qv,z,s.Integer(0)];K=s.QQ.frac_field(v,xi);C=[[K.zero for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(values),PAIRS):co=K.from_sympy(s.cancel(co));C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert P==K.from_sympy(-(v-1)**4*(v+1)/2)
for pair in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+pair)
CC=DM(C,(12,12),K);AA=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*AA.inv();assert(CC-graph*AA*graph.transpose()).is_zero_matrix;KC=s.QQ_I.frac_field(v,xi);a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(e)for e in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,eta_expr*b*b+b*c+xi*a*a+a*c]],*[s.I*e for e in WEDGES]);frame=DM.from_Matrix(frame0).convert_to(KC);RR=frame*graph.convert_to(KC);WW=frame*CC.convert_to(KC)*frame.transpose();wd=[co for row in WW.to_list()for co in row];ii=KC.from_sympy(s.I);assert all(wd[RIGHT[j]]+ii*wd[j]==KC.zero for j in range(256));B=GaussianMultivariateFunctionField(v,xi);delta=B.from_sympy((v*v-1)*(v*v+1)*(v*xi-1)).real;audited=[B.from_fraction_field(KC,co)for row in RR.to_list()for co in row]+[B.from_fraction_field(K,co)for row in C for co in row]+[B.from_sympy(eta_expr),B.from_fraction_field(K,1/P)]
for co in audited:
 den=co.den
 while not den.is_constant():
  g=den.gcd(delta);assert not g.is_constant(),str(den);den=den//g
assert s.cancel((eta_expr*(v*v+1)**2+4)/(4*v)-xi)==0
boundary=[s.factor(c.subs(v,0)*2)for c in values];expected=[3*xi,-1,-2,2,s.Rational(-3,2),2-2*xi,-2,-1,-3,1,0,0];assert all(s.cancel(a-b)==0 for a,b in zip(boundary,expected))
out={'status':'EXACT_REGULAR_BOUNDARY_EXTENSION_OF_PROVED_GENERIC_H6','eta_chart':str(eta_expr),'chart_P':str(K.to_sympy(P)),'chart_coordinates':list(map(str,values)),'boundary_eta':-4,'boundary_u10':0,'boundary_normalized_q1_coordinates':list(map(str,boundary)),'boundary_P_normalized_q1':'-4','denominator_audits':len(audited),'all_closed_boundary_A6_lower_bound':88,'growth_dependency':'608 exact generic H6=88; birational parameter substitution and regular raw matrix at v=0','seconds':time.monotonic()-start};Path('work/2845_boundary_growth_extension.json').write_text(json.dumps(out,indent=2)+'\n');print('REGULAR_WEAK_SURFACE_BOUNDARY_EXTENSION_PASS',time.monotonic()-start,flush=True)
