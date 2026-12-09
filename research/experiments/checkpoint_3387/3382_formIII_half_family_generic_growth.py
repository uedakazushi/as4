from pathlib import Path
import sys,json,time,itertools
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
st=time.monotonic();rho=s.Symbol('rho',real=True);d=json.loads(Path('work/3381_formIII_half_new_family.json').read_text());X=s.Matrix([[s.sympify(c,locals={'rho':rho})for c in row]for row in d['normalized_SS_to_wedge_graph']]);a,b,c,dd=Y;F=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*w for w in WEDGES]);relations=F*s.eye(6).col_join(X);K=s.QQ_I.frac_field(rho);raw=DM.from_Matrix(relations).convert_to(K).to_list();base=GaussianMultivariateFunctionField(rho);primal=[[(i,j,base.from_fraction_field(K,raw[4*i+j][col]))for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];print('HALF_NEW_FAMILY_EXACT_GROWTH_START',time.monotonic()-st,flush=True);H,steps=hilbert(primal,base,6);rec={'status':'EXACT_GENERIC_HALF_FAMILY_HILBERT_NOT_AS_PROOF_BY_ITSELF','rho':'rho','P_unit_domain':'4rho-1 !=0','generic_H_through6':H,'expected_AS4':[1,4,10,20,35,56,84],'strict_growth_obstruction':any(H[i]>[1,4,10,20,35,56,84][i]for i in range(min(len(H),7))),'steps':steps,'seconds':time.monotonic()-st};Path('work/3382_formIII_half_family_generic_growth.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('HALF_NEW_FAMILY_GENERIC_H',H,rec['strict_growth_obstruction'],time.monotonic()-st,flush=True)
