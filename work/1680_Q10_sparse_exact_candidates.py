import sys,json,sympy as s
from itertools import combinations,product
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);out=[]
for eps in(0,1):
 vals={0:1,7:1,14:eps,15:-2,17:2};C=s.zeros(12)
 for z,(a,b)in zip(D['kernel']*s.Matrix([vals.get(j,0)for j in range(20)]),combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
 print('CANDIDATE',eps,'CRANK',C.rank(),'SSdet',C[:6,:6].det(),flush=True)
 if C.rank()!=6:continue
 R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,6);print('EPSILON',eps,dims,flush=True);out.append({'coordinates':vals,'dimensions':dims,'stages':stages})
Path('work/1680_Q10_sparse_exact_candidates_report.json').write_text(json.dumps(out,indent=2)+'\n')
