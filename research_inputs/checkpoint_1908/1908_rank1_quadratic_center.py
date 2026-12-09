import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);vals={0:1,1:1,8:1,11:-1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.expand);M=s.Matrix.hstack(s.kronecker_product(s.eye(4),R),s.kronecker_product(R,s.eye(4)));N=s.Matrix.hstack(*M.T.nullspace()).T;assert N.rows==20
blocks=[]
for j in range(4):
 B=s.zeros(64,16)
 for u in range(16):B[4*u+j,u]+=1;B[16*j+u,u]-=1
 blocks.append(N*B)
Z=s.Matrix.vstack(*blocks);ker=Z.nullspace();print('CENTER_DEG2_DIM',len(ker)-6,flush=True)
row=s.Matrix.hstack(R,*ker);_,piv=row.rref();print('CENTRAL_REPRESENTATIVES',[[ (str(Y[j])+str(Y[k]),str(row[4*j+k,col])) for j,k in product(range(4),repeat=2) if row[4*j+k,col]!=0] for col in piv if col>=6],flush=True)
