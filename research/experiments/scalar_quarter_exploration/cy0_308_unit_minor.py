import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
r=s.symbols('r');rec=json.load(open('work/308_l_b_nonzero_generic.json'));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);M0=M.subs(r,0);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);det=DomainMatrix.from_Matrix(M[rows,cols]).convert_to(s.QQ_I.poly_ring(r)).det().as_expr();print('MINOR_SIZE',len(rows),'DET',s.factor(det),flush=True);rec['constraint_rows']=rows;rec['constraint_cols']=cols;rec['constraint_determinant']=str(s.factor(det));Path('work/308_l_b_nonzero_generic_unit.json').write_text(json.dumps(rec,indent=2)+'\n')
