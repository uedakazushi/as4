import sys,json,sympy as s,time
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_multivariate_hilbert import hilbert
x=json.load(open('work/1641_line_probes/binary_rankone_nonzero.json'));D=reconstruct([s.sympify(q,locals=dict(zip('abcd',Y)))for q in x['quadrics']]);N=D['kernel'];vals={0:1,9:1,13:-2,15:2};co=N*s.Matrix([vals.get(j,0)for j in range(N.cols)]);C=s.zeros(12)
for z,(a,b)in zip(co,combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
print('PF',D['SS_Pfaffian'].subs({v:vals.get(j,0)for j,v in enumerate(D['symbols'])}),'CRANK',C.rank(),'SSDET',C[:6,:6].det(),flush=True)
if C.rank()!=6:raise ValueError('Candidate from unverified discovery basis is invalid')
R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];print('R',R,flush=True);dims,stages=hilbert(relations,K,5);print('DIMS',dims,flush=True);Path('work/1649_line_rankone_nonzero_candidate_growth_report.json').write_text(json.dumps({'values':vals,'SSdet':str(C[:6,:6].det()),'ranksix':True,'dimensions':dims,'stages':stages},indent=2,default=str)+'\n')
