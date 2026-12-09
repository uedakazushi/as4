import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);v=D['symbols'];coeff=D['kernel']*s.Matrix(v);C=s.zeros(12)
for co,(j,k) in zip(coeff,PAIRS):C[j,k]=co;C[k,j]=-co
frame=D['frame'];rows=list(frame.T.rref()[1]);left=frame[rows,:].inv();o,A,B=s.symbols('o A B');Gs={'shear':s.Matrix([[1,0,o,0],[0,1,0,o],[0,0,1,0],[0,0,0,1]]),'torus':s.diag(A,A,B,B),'sign':s.diag(1,-1,-1,1),'swap':s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]])};report={}
for name,G in Gs.items():
 image=s.kronecker_product(G,G)*frame;H=(left*image[rows,:]).applyfunc(s.expand);assert image==frame*H;CC=(H*C*H.T).applyfunc(s.expand);new=[CC[PAIRS[j][0],PAIRS[j][1]] for j in D['free_rows']];assert (CC-C.subs(dict(zip(v,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(12)
 print(name,list(map(s.factor,new)),flush=True);report[name]=list(map(str,new))
Path('work/1910_rank1_normalizer_action.json').write_text(json.dumps(report,indent=2)+'\n')
