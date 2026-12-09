import json,sympy as s,sys,time
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,z=s.symbols('t z')
# Nonzero t chart; root values of z need separate kernel checks.
U=[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d+z*a*a];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(z);dm=DomainMatrix.from_Matrix(M).convert_to(dom);print('MATRIX_READY',flush=True);N=dm.nullspace().to_Matrix().applyfunc(s.expand);print('GENERIC_KERNEL',N.rows,flush=True);Path('work/306_plane4_raw.json').write_text(json.dumps({'U':list(map(str,U)),'kernel':[[str(v)for v in N.row(i)]for i in range(N.rows)]},indent=2)+'\n')
# At all special values detected by denominator/pivot certificate, rebuild full kernel.
print('KERNEL_ROW_FACTORS',[s.factor(s.gcd_list(list(N.row(i))))for i in range(N.rows)],flush=True)
