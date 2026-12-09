import sys,json,sympy as s
from itertools import combinations,product
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);v=D['symbols'];q5,q8,q9=s.symbols('q5 q8 q9');records=[]
for sign in(1,-1):
 h=(-1+sign*s.I)/4;vals={0:2*h-((4*h-1)*q8-2*q5)*q9/2,1:1,3:4*h*q8-2*q5,4:-2*h*q9,5:q5,6:(h-s.Rational(1,2))*q9,7:1,8:q8,9:q9,11:1,15:4*h,16:-2*h,17:2};subs={v[j]:vals.get(j,0)for j in range(20)};assert all(s.expand(p.subs(subs,simultaneous=True))==0 for p in D['bordered_constraints']);P=s.factor(D['SS_Pfaffian'].subs(subs,simultaneous=True));assert s.expand(h*P-1)==0;C=s.zeros(12)
 for co,(a,b)in zip(D['kernel']*s.Matrix([vals.get(j,0)for j in range(20)]),combinations(range(12),2)):C[a,b]=co;C[b,a]=-co
 R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=GaussianMultivariateFunctionField(q5,q8,q9);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,3);print('BRANCH',sign,'GENERIC',dims,flush=True);records.append({'sign':sign,'h':str(h),'coordinates':{str(j):str(co)for j,co in vals.items()},'dimensions':dims,'stages':stages})
Path('work/1685_Q10_ranktwo_generic_growth_report.json').write_text(json.dumps(records,indent=2)+'\n')
