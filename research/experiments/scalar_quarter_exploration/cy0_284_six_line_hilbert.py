import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from verify_x_full22 import exact_hilbert_from_coefficients
j=json.load(open('work/284_six_line_family.json'));x=s.Symbol('x');B=s.Matrix(j['B']);Z=s.Matrix(j['Z'])
for val in[2,1,3]:
 R0=Z.subs(x,val)*B.subs(x,val);R=R0[:,R0.rref()[1]];relations=[[(i,k,s.QQ_I.from_sympy(R[4*i+k,col]))for i,k in itertools.product(range(4),repeat=2)if R[4*i+k,col]]for col in range(6)];dims,cert=exact_hilbert_from_coefficients(relations,s.QQ_I,6);print('x',val,'A Hilbert',dims,flush=True)
 ER=s.Matrix.hstack(*R.T.nullspace());erel=[[(i,k,s.QQ_I.from_sympy(ER[4*i+k,col]))for i,k in itertools.product(range(4),repeat=2)if ER[4*i+k,col]]for col in range(10)];edims,ecert=exact_hilbert_from_coefficients(erel,s.QQ_I,5);print('x',val,'quadratic E Hilbert',edims,flush=True)
