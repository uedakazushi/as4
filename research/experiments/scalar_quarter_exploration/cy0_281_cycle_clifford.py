import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
x=s.Symbol('x');a,b,c,d=Y;J=s.diag(1,-1,1,-1);mon=[Y[i]*Y[j]for i in range(4)for j in range(i,4)];S=s.Matrix.hstack(*map(tensor_quad,mon));out=[]
for rec in json.load(open('work/281_cycle_untwist.json')):
 ep=rec['epsilon'];R=s.Matrix(rec['R_twist']);C=(s.kronecker_product(s.eye(4),J)*R).applyfunc(s.expand);assert all(C[4*i+j,k]==C[4*j+i,k]for i in range(4)for j in range(4)for k in range(6));D=[a*c,b*d,a*b+a*d+b*c/x+c*d,a*a-ep*b*b/x+ep*c*c/x+d*d];N=s.Matrix.hstack(*map(tensor_quad,D));assert (C.T*N).applyfunc(s.expand)==s.zeros(6,4);assert N.rank()==4
 print('eps',ep,'dual quadrics',D,flush=True);out.append({'epsilon':ep,'clifford_relations':C.tolist(),'dual_quadrics':list(map(str,D))})
Path('work/281_cycle_clifford.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
