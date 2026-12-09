from pathlib import Path
import json,sympy as s,sys
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from rect_minor import ordered_det
k,t,z=s.symbols('k t z');pars=[k,t,z];ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));count=0
initial=[tag+str(e)for e in range(2)for tag in ['L','L01','L00','C','C01','C00','B','B01','B00']]+['E','E0','E001','E000','Kuy','Kuz','Ku','Kwy','Kwz','Kw','Kyz','Ky','Kz','K0']
for f in sorted(Path('work').glob('361_*_full.json')):
 if f.name[len('361_D1_sq_'):-10]not in initial:continue
 r=json.loads(f.read_text());U=[s.sympify(q)for q in r['U']];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);N=s.Matrix(r['N']);n=N.rows;assert(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(DomainMatrix.from_Matrix(N[:,r['kernel_pivot']]).convert_to(s.QQ_I.poly_ring(*pars)).det().as_expr()-s.sympify(r['kernel_determinant']))==0
 det=ordered_det(M[r['constraint_rows'],r['constraint_cols']],pars);assert s.expand(det-s.sympify(r['constraint_determinant']))==0 and det!=0
 zz=s.symbols('z:'+str(n));A=s.zeros(11)
 for val,(j,l)in zip(N.T*s.Matrix(zz),ij):A[j,l]=val;A[l,j]=-val
 C=(D*A*D).applyfunc(s.expand);assert C==s.Matrix(r['C']).applyfunc(s.expand)
 def pf4(ix):
  j,l,m,n=ix;return s.expand(C[j,l]*C[m,n]-C[j,m]*C[l,n]+C[j,n]*C[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+l]for j in range(5)))for l in range(6)];assert H==[s.expand(s.sympify(h))for h in r['H']];count+=1;print('GENERIC_ONLY_PASS',f.stem,n,flush=True)
assert count==32
print('PASS:32 generic full kernels and H formulas,ONLY where BOTH stored minors are nonzero;all omitted boundaries unresolved.')
