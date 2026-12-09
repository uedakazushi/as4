import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product,permutations
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);v=D['symbols'];values={0:1,1:1,8:1,11:-1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
assert C.rank()==6;R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.simplify);print('PS',D['SS_Pfaffian'].subs({vv:values.get(j,0) for j,vv in enumerate(v)}),flush=True)
for col in range(6):print('R',col,[(str(Y[j])+str(Y[k]),str(R[4*j+k,col])) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0],flush=True)
K=s.QQ_I;rels=[[(j,k,K.from_sympy(s.expand(R[4*j+k,col]))) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0] for col in range(6)];H,st=hilbert(rels,K,5);print('H',H,flush=True)
for order in permutations(range(4)):
 rank={j:k for k,j in enumerate(order)};words=sorted(product(range(4),repeat=2),key=lambda w:(rank[w[0]],rank[w[1]]),reverse=True);M=s.Matrix([[R[4*j+k,col] for j,k in words] for col in range(6)]);rr,piv=M.rref();leads=[words[j] for j in piv]
 if all(rank[i]>rank[j] for i,j in leads):print('POSSIBLE_ORDER',order,flush=True)
