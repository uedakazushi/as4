import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import product,permutations
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;q=s.Symbol('q',real=True,nonzero=True);D=reconstruct([a*a,b*b,a*c,b*d,a*d-b*c,c*d]);values={0:1,2:1,5:1/q**2,6:1/q,10:q,11:1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
assert s.cancel(D['SS_Pfaffian'].subs(dict(zip(D['symbols'],[values.get(j,0) for j in range(12)])),simultaneous=True)-2/q)==0
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);assert (W-R*C[:6,:6]*R.T).applyfunc(s.cancel)==s.zeros(16)
for col in range(6):print('R',col,[(str(Y[j])+str(Y[k]),str(R[4*j+k,col])) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0],flush=True)
for value in [1,2]:
 K=s.QQ_I;RR=R.subs(q,value);rels=[[(j,k,K.from_sympy(s.expand(RR[4*j+k,col]))) for j,k in product(range(4),repeat=2) if RR[4*j+k,col]!=0] for col in range(6)];H,_=hilbert(rels,K,5);print('H_SAMPLE',value,H,flush=True)
for order in permutations(range(4)):
 rank={j:k for k,j in enumerate(order)};words=sorted(product(range(4),repeat=2),key=lambda w:(rank[w[0]],rank[w[1]]),reverse=True);MM=s.Matrix([[R[4*j+k,col] for j,k in words] for col in range(6)]);rr,piv=MM.rref();leads=[words[j] for j in piv]
 if all(rank[i]>rank[j] for i,j in leads):print('POSSIBLE_PBW_ORDER',order,flush=True)
Path('work/1989_toric_S0_candidate.json').write_text(json.dumps({'parameter':'q!=0','SS':'2/q','relations':[[str(co) for co in R[:,col]] for col in range(6)]},indent=2)+'\n')
