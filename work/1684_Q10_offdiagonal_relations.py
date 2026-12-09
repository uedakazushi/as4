import sys,sympy as s,json
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);p,q=s.symbols('p q');values={0:1,7:1,15:p,16:(q-2)/2,17:q};C=s.zeros(12)
for co,(a,b)in zip(D['kernel']*s.Matrix([values.get(j,0)for j in range(20)]),combinations(range(12),2)):C[a,b]=co;C[b,a]=-co
R=(D['frame']*C[:,:6]).applyfunc(s.expand);leads=[(1,0),(2,0),(3,0),(2,1),(3,1),(3,2)];rows=[4*a+b for a,b in leads];G=(R*R[rows,:].inv()).applyfunc(s.cancel);print('LEADDET',s.factor(R[rows,:].det()),flush=True)
for j,lead in enumerate(leads):print(lead,{w:s.factor(-G[4*w[0]+w[1],j])for w in __import__('itertools').product(range(4),repeat=2)if w!=lead and G[4*w[0]+w[1],j]!=0},flush=True)
