import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product,permutations
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);N=D['kernel'];lam=s.Symbol('lam');values={3:1,4:-1,6:-s.Rational(1,2),7:1,9:1,14:1,16:-1};C=s.zeros(12)
for z,(a,b)in zip(N*s.Matrix([values.get(j,0)for j in range(20)]),combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
R=(D['frame']*C[:,:6]).applyfunc(s.expand);print('R',R,flush=True);out=[]
from exact_multivariate_hilbert import hilbert
K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,6);print('EXACT_DIMS',dims,flush=True)

for order in permutations(range(4)):
 key=lambda w:tuple(order.index(j)for j in w);leads=[w for w in product(range(4),repeat=2)if key(w)>key(w[::-1])];rows=[4*a+b for a,b in leads];det=s.factor(R[rows,:].det())
 if not det:continue
 G=(R*R[rows,:].inv()).applyfunc(s.cancel);rules={lead:{w:s.expand(-G[4*w[0]+w[1],j])for w in product(range(4),repeat=2)if w!=lead and G[4*w[0]+w[1],j]!=0}for j,lead in enumerate(leads)}
 if any(key(w)>=key(lead)for lead,rhs in rules.items()for w in rhs):continue
 def nf(poly):
  pending={w:s.expand(co)for w,co in poly.items()if co};out={}
  while pending:
   w=max(pending,key=key);co=pending.pop(w);hit=next((j for j in range(len(w)-1)if w[j:j+2]in rules),None)
   if hit is None:out[w]=s.expand(out.get(w,0)+co)
   else:
    for rr,cc in rules[w[hit:hit+2]].items():
     ww=w[:hit]+rr+w[hit+2:];value=s.expand(pending.get(ww,0)+co*cc)
     if value:pending[ww]=value
     else:pending.pop(ww,None)
  return{w:co for w,co in out.items()if co}
 bad=[];critical=[]
 for a,b,c in product(range(4),repeat=3):
  if(a,b)not in rules or(b,c)not in rules:continue
  critical.append((a,b,c));poly={}
  for w,co in rules[a,b].items():poly[w+(c,)]=poly.get(w+(c,),0)+co
  for w,co in rules[b,c].items():poly[(a,)+w]=poly.get((a,)+w,0)-co
  if nf(poly):bad.append((a,b,c))
 print('ORDER',order,'BAD',bad,'DET',det,'RULES',rules,flush=True)
 if not bad:out.append({'order':order,'det':str(det),'rules':[{str(k):str(v)for k,v in rr.items()}for rr in rules.values()]})
Path('work/1688_Q10_uzero_canonical_PBW_report.json').write_text(json.dumps(out,indent=2)+'\n')
