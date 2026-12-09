import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[3],Y[1]*Y[2]-Y[0]**2]);q0,q5,q8,q10,q11=s.symbols('q0 q5 q8 q10 q11');coords=[q0,0,0,-q5-2*q8,2,q5,-1,-1,q8,0,q10,q11,0,0,1,0,-1];C=s.zeros(12)
for z,(a,b)in zip(D['kernel']*s.Matrix(coords),combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=GaussianMultivariateFunctionField(q0,q5,q8,q10,q11);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,3);print('GENERIC',dims,flush=True);Path('work/1671_Q11_v14one_generic_growth_report.json').write_text(json.dumps({'dimensions':dims,'stages':stages,'reason':'Exact generic polynomial cubic rank bounds every fiber from above.'},indent=2)+'\n')
