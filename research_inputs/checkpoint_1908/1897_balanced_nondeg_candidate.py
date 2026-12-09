import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product,permutations
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
rec=json.load(open('work/1896_balanced_rank2_nondeg_sample.json'));loc=dict(zip(['a','b','c','d'],Y));D=reconstruct([s.sympify(q,locals=loc) for q in rec['quadrics']]);t=s.Symbol('t',real=True);values={1:1,4:t/2,8:t,10:-(1+t*t)/2};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
P=s.factor(C[:6,:6].det());print('SSDET',P,flush=True);R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);assert (R*C[:6,:6]*R.T-W).applyfunc(s.cancel)==s.zeros(16)
for col in range(6):print('R',col,[(str(Y[j])+str(Y[k]),str(R[4*j+k,col])) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0],flush=True)
for value in [1,2]:
 K=s.QQ_I;RR=R.subs(t,value);rels=[[(j,k,K.from_sympy(s.expand(RR[4*j+k,col]))) for j,k in product(range(4),repeat=2) if RR[4*j+k,col]!=0] for col in range(6)];H,st=hilbert(rels,K,5);print('CANDIDATE_H',value,H,flush=True)
# Candidate quadratic rewrite systems for all variable permutations.
allrules=[]
for order in permutations(range(4)):
 rank={j:k for k,j in enumerate(order)};words=sorted(product(range(4),repeat=2),key=lambda w:(rank[w[0]],rank[w[1]]),reverse=True);M=s.Matrix([[R[4*j+k,col] for j,k in words] for col in range(6)]);rr,piv=M.rref();leads=[words[j] for j in piv]
 if all(rank[i]>rank[j] for i,j in leads):
  rules={lead:{words[k]:s.cancel(-rr[row,k]) for k in range(16) if k not in piv and rr[row,k]!=0} for row,lead in enumerate(leads)};print('POSSIBLE_PBW_ORDER',order,'rules',rules,flush=True);allrules.append({'order':list(order),'rules':[{'lead':list(lead),'rhs':[[list(w),str(co)] for w,co in rhs.items()]} for lead,rhs in rules.items()]})
Path('work/1897_balanced_nondeg_candidate.json').write_text(json.dumps({'SSdet':str(P),'relations':[[str(co) for co in R[:,col]] for col in range(6)],'possible_PBW_orders':allrules},indent=2)+'\n')
