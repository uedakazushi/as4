"""Original rational formIII family: exact PBW-order search, no ambient-necessity claim."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([(3*q*q+1)/(2*q*q),(-q*q-2*q+1)/(2*q),-1,1/q,(-3*q*q+2*q-1)/(4*q),2-q,(q*q+1)**2/(4*q),(-q*q+2*q+1)/2,(-3*q*q+2*q-1)/(2*q),(q*q+1)/2,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(z)for z in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+q*a*c]],*[s.I*z for z in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));cases=[]

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
base=GaussianMultivariateFunctionField(q);raw=relations.to_list();primal=[[(i,j,base.from_fraction_field(K,raw[4*i+j][col]))for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];H,report=hilbert(primal,base,6);out={'status':'PASS_GENERIC_EXACT_HILBERT','scope':'Exact entire degree<=6 generic rational-family Hilbert calculation; candidatecoverage remains open. IfH6>84 it rulesoutfamilyAS onallclosedregularcoefficientfibers by finiteMacaulaygenericrankupper, not semicontinuity inwrongdirection.','parameter':'q=lambda','H':H,'degrees':report,'seconds':time.monotonic()-start};Path('work/2529_form_III_generic_growth6.json').write_text(json.dumps(out,indent=2)+'\n');print('GENERIC_FORM_III_EXACT_GROWTH6_FINISHED',H,'SECONDS',time.monotonic()-start,flush=True)
