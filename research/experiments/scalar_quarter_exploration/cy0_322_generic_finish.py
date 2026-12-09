import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from poly_det_units import unit_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
r,t,v,w,x,y=s.symbols('r t v w x y');pars=[r,t,v,w,x,y];rec=json.loads(Path('work/321_targeted_full.json').read_text());U=list(map(s.sympify,rec['U']));ij=list(combinations(range(11),2));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);value=unit_det(M[rec['constraint_rows'],rec['constraint_cols']],pars,True);assert s.expand(value-s.sympify(rec['constraint_determinant']))==0;print('M_MINOR',value,flush=True)
N=s.Matrix(rec['N']);B=s.zeros(11);co=s.symbols('z:'+str(N.rows))
for val,(j,k)in zip(N.T*s.Matrix(co),ij):B[j,k]=val;B[k,j]=-val
D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
def pf4(ix):
 j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/322_generic_full.json').write_text(json.dumps(rec,indent=2)+'\n')
