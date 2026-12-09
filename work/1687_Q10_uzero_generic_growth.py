import sys,json,sympy as s
from itertools import combinations,product
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);v=D['symbols'];q0,q8,q9=s.symbols('q0 q8 q9');vals={0:q0,3:q9-q8,4:-q9,5:-q8/2,6:-q9/2,7:1,8:q8,9:q9,14:1,16:-1};subs={v[j]:vals.get(j,0)for j in range(20)};assert all(s.expand(p.subs(subs,simultaneous=True))==0 for p in D['bordered_constraints']);P=s.factor(D['SS_Pfaffian'].subs(subs,simultaneous=True));assert P==q9*q9;C=s.zeros(12)
for co,(a,b)in zip(D['kernel']*s.Matrix([vals.get(j,0)for j in range(20)]),combinations(range(12),2)):C[a,b]=co;C[b,a]=-co
R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=GaussianMultivariateFunctionField(q0,q8,q9);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,3);print('GENERIC',dims,flush=True);Path('work/1687_Q10_uzero_generic_growth_report.json').write_text(json.dumps({'coordinates':{str(j):str(co)for j,co in vals.items()},'dimensions':dims,'stages':stages,'PSS':str(P)},indent=2)+'\n')
