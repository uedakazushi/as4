import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product,permutations
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);v=D['symbols'];p,q,h,k=s.symbols('p q h k',real=True)
# First QQ minimal component:v3=0,v8=-v11,v6²=2(v0-v1)v11. SS!=0 forcesv11!=0,so normalizev11=1.
values={0:p+h*h/2,1:p,2:-2*q,3:0,4:h/2,5:q,6:h,7:0,8:-1,9:k,10:0,11:1};C=s.zeros(12)
for co,(j,ell) in zip(D['kernel']*s.Matrix([values[j] for j in range(12)]),PAIRS):C[j,ell]=co;C[ell,j]=-co
print('PS',s.factor(D['SS_Pfaffian'].subs({vv:values[j] for j,vv in enumerate(v)},simultaneous=True)),flush=True)
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);assert (W-R*C[:6,:6]*R.T).applyfunc(s.cancel)==s.zeros(16)
for col in range(6):print('R',col,[(str(Y[j])+str(Y[ell]),str(R[4*j+ell,col])) for j,ell in product(range(4),repeat=2) if R[4*j+ell,col]!=0],flush=True)
Path('work/1907_rank1_component_families.json').write_text(json.dumps({'component':'FirstQQminimalcomponent;v11normalized1','parameters':['p','q','h','k'],'SS':str(s.factor(D['SS_Pfaffian'].subs({vv:values[j] for j,vv in enumerate(v)},simultaneous=True))),'relations':[[str(co) for co in R[:,col]] for col in range(6)]},indent=2)+'\n')
