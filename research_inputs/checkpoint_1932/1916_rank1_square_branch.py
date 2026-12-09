import sys,json
sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);v=D['symbols'];sub={v[2]:-2*v[5],v[4]:v[6]/2,v[7]:0,v[10]:0,v[0]:2*v[9]+2*s.I*v[5]};coeff=(D['kernel']*s.Matrix(v)).subs(sub,simultaneous=True);C=s.zeros(12)
for co,(j,k) in zip(coeff,PAIRS):C[j,k]=s.expand(co);C[k,j]=-s.expand(co)
P=s.factor(D['SS_Pfaffian'].subs(sub,simultaneous=True));print('PS',P,flush=True);print('INVERT_START',flush=True)
inv=C[:6,:6].inv(method='DM');B=(C[6:,:6]*inv).applyfunc(s.cancel);print('INVERT_DONE',flush=True)
for sign in [1,-1]:
 u=s.zeros(6,1);u[0]=sign*2*s.I;u[2]=-1
 print('SQUARE',sign,[s.factor(co) for co in B*u],flush=True)
