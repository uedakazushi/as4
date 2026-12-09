import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.loads(Path('work/348_single_linear_variable.json').read_text());N=s.Matrix(r['N']);U=[s.sympify(q)for q in r['U']];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(13),2));ts=[];ds=[];fs=[]
for row in N.tolist():
 T=s.zeros(13)
 for val,(j,k)in zip(row,ij):T[j,k]=val;T[k,j]=-val
 S=sum((T[6,k]*s.Matrix(4,4,list(tensor_quad(U[k])))for k in range(7)),s.zeros(4));O=sum((T[6,7+k]*s.Matrix(4,4,list(K[k]))for k in range(6)),s.zeros(4));D=O-s.I*S
 ts.append(T);ds.append(D);fs.append(Z*T)
A=s.Matrix.hstack(*[s.Matrix([D[j,k]for j in range(4)for k in range(4)if k!=2])for D in ds]);L=DomainMatrix.from_Matrix(A).convert_to(s.QQ_I).nullspace().to_Matrix();print('CONSTRAINED_DIM',L.rows,flush=True)
Dflat=[];DTflat=[];F6=[];F7=[]
for row in L.tolist():
 D=sum((v*B for v,B in zip(row,ds)),s.zeros(4));F=sum((v*B for v,B in zip(row,fs)),s.zeros(16,13));Dflat+=list(D);DTflat+=list(D.T);F6+=list(F[:,6]);F7+=list(F[:,7])
Q=s.Matrix.hstack(s.Matrix(Dflat),s.Matrix(DTflat));print('D_SPAN',Q.rank(),flush=True)
for tag,values in [('SYM',F6),('COMM',F7)]:
 try:print(tag,Q.gauss_jordan_solve(s.Matrix(values)),flush=True)
 except ValueError:print(tag,'NOT_SPANNED',flush=True)
Path('work/349_syzygy_rankone.json').write_text(json.dumps({'coefficient_constraints':[[str(v)for v in row]for row in A.tolist()],'constrained_kernel':[[str(v)for v in row]for row in L.tolist()]},indent=2)+'\n')
