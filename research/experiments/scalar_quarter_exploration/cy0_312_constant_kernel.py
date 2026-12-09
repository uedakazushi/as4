import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
l=s.symbols('l');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6))
for name in ['x1_e0','x1_e1']:
 rec=json.load(open('work/312_'+name+'_minimal.json'));U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);cols=rec['extra_constraint_cols'];rows=rec['extra_constraint_rows'];free=[j for j in range(55)if j not in cols];N=s.Matrix(rec['N']);N=(N[:,free].inv()*N).applyfunc(s.cancel);assert all(s.denom(v).is_number for v in N);assert(M*N.T).applyfunc(s.expand)==s.zeros(256,7);assert N[:,free]==s.eye(7);z=s.symbols('z:7');B=s.zeros(11)
 for co,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=co;B[k,j]=-co
 C=(D*B*D).applyfunc(s.expand);rec.update(N=[[str(v)for v in row]for row in N.tolist()],C=[[str(v)for v in row]for row in C.tolist()],kernel_pivot=free,kernel_determinant='1',constraint_rows=rows,constraint_cols=cols,constraint_determinant=rec['extra_constraint_determinant']);Path('work/312_'+name+'_minimal.json').write_text(json.dumps(rec,indent=2)+'\n');print(name,'FULL_KERNEL_CONSTANT_MINORS',rec['constraint_determinant'],flush=True)
