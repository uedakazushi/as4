import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product,permutations
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);p,q,k=s.symbols('p q k',real=True);values={0:p,1:p,2:-2*q,5:q,8:-1,9:k,11:1};C=s.zeros(12)
for co,(j,ell) in zip(D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,ell]=co;C[ell,j]=-co
F=D['frame']*C[:,:6];rows=list(F.T.rref()[1]);R=(F*F[rows,:].inv()).applyfunc(s.factor);print('RELATION_PIVOTS',rows,flush=True)
for col in range(6):print('R',col,[(str(Y[j])+str(Y[ell]),str(R[4*j+ell,col])) for j,ell in product(range(4),repeat=2) if R[4*j+ell,col]!=0],flush=True)
Path('work/1912_rank1_first_component_normalized.json').write_text(json.dumps({'parameters':['p','q','k'],'SS':str(s.factor(D['SS_Pfaffian'].subs({vv:values.get(j,0) for j,vv in enumerate(D['symbols'])},simultaneous=True))),'pivot_rows':rows,'relations':[[str(co) for co in R[:,col]] for col in range(6)]},indent=2)+'\n')
