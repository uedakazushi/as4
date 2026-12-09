import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;U=[a*a,a*c,a*d,c*c,c*d,d*d,a*b];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(13),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I;N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);print('KERNEL',N.rows,flush=True);out=[]
for j in range(N.rows):
 C=s.zeros(13)
 for val,(l,m)in zip(N.row(j),ij):C[l,m]=val;C[m,l]=-val
 v=Z*C[:,6];out.append(v)
 if any(v):print('COLUMN',j,list(v),flush=True)
print('COLUMN_SPAN_RANK',s.Matrix.hstack(*out).rank(),flush=True)
rowscols=list(DomainMatrix.from_Matrix(M).convert_to(dom).rref()[1]);rows=list(DomainMatrix.from_Matrix(M[:,rowscols].T).convert_to(dom).rref()[1]);print('M_MINOR',dom.to_sympy(DomainMatrix.from_Matrix(M[rows,rowscols]).convert_to(dom).det()),flush=True);kp=list(N.rref()[1]);print('N_MINOR',dom.to_sympy(DomainMatrix.from_Matrix(N[:,kp]).convert_to(dom).det()),flush=True)
Path('work/348_single_linear_variable.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()],'constraint_rows':rows,'constraint_cols':rowscols,'kernel_pivot':kp,'column':6},indent=2)+'\n')
