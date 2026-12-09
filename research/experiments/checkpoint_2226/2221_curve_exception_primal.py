import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
z=s.Symbol('z',real=True);zz=2*s.sqrt(3)/3;t=zz-zz**3;a,b,c,d=Y;K=s.QQ.algebraic_field(s.I,s.sqrt(3));rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json'));column=[s.sympify(co,locals={'z':z}).subs(z,zz).expand()for co in rec['polynomial_kernel_column_3z_scaled']];C=s.zeros(12)
for co,(j,k)in zip(column,PAIRS):C[j,k]=co;C[k,j]=-co
CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c]],*[s.I*co for co in WEDGES])).convert_to(K);R=frame*T;orth=R.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j]]for rr in orth];print('START_HILBERT_EXCEPTION',flush=True);HH,_=hilbert(dual,K,5);print('EXCEPTION_DUAL_H',HH,flush=True);primal=[[(i,j,R.to_list()[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if R.to_list()[4*i+j][k]]for k in range(6)];HP,_=hilbert(primal,K,5);print('EXCEPTION_PRIMAL_H',HP,flush=True);Path('work/2221_curve_exception_primal.json').write_text(json.dumps({'z_squared':'4/3','dual_H':HH,'primal_H':HP,'AS_regular':'NOT_PROVED'},indent=2)+'\n')
