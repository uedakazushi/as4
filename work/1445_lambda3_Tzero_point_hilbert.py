import sys,json,sympy as s
from pathlib import Path
from itertools import permutations,product
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
q,t=s.symbols('q s');rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=s.Matrix([[s.expand(s.cancel(s.sympify(c,locals={'q':q,'s':t}).subs({q:s.Rational(1,2),t:s.Rational(5,3)})))for c in row]for row in rec['R']]);K=s.QQ_I;RR,piv=DM.from_Matrix(R.T).convert_to(K).rref();assert len(piv)==6;R=RR.to_Matrix().T;relations=[[(j//4,j%4,K.from_sympy(R[j,k]))for j in range(16)if R[j,k]!=0]for k in range(6)];dims,stages=hilbert(relations,K,6);print('RATIONAL_TZERO_HILBERT',dims,flush=True);N=DM.from_Matrix(R.T).convert_to(K).nullspace().to_Matrix();dual=[[(j//4,j%4,K.from_sympy(N[k,j]))for j in range(16)if N[k,j]!=0]for k in range(10)];dd,ds=hilbert(dual,K,5);Path('work/1445_lambda3_rational_generic_sample_report.json').write_text(json.dumps({'scope':'OneQQIpointq1/2s5/3(r4/3,Tzero);explorationonly.','H_A':dims,'H_dual':dd,'stages_A':stages,'stages_dual':ds,'relations':[[str(c)for c in row]for row in R.tolist()]},indent=2)+'\n');words=list(product(range(4),repeat=2));success=[];possible=[]
for order in permutations(range(4)):
 key=lambda w:tuple(order.index(a)for a in w);ordered=sorted(words,key=key,reverse=True);cols=[words.index(w)for w in ordered];E,piv=DM.from_Matrix(R.T[:,cols]).convert_to(K).rref();leads=[ordered[j]for j in piv]
 if len(leads)!=6 or set(leads)!={(a,b)for a,b in words if order.index(a)>order.index(b)}:continue
 possible.append(order);rules={leads[j]:{ordered[k]:-co for k,co in enumerate(row)if co and k!=piv[j]}for j,row in enumerate(E.to_list())}
 def nf(pp):
  pp={w:c for w,c in pp.items()if c};out={}
  while pp:
   w=max(pp,key=key);co=pp.pop(w);hit=next((j for j in range(len(w)-1)if w[j:j+2]in rules),None)
   if hit is None:out[w]=out.get(w,K.zero)+co
   else:
    for rr,c in rules[w[hit:hit+2]].items():
     ww=w[:hit]+rr+w[hit+2:];cc=pp.get(ww,K.zero)+co*c
     if cc:pp[ww]=cc
     else:pp.pop(ww,None)
  return{w:c for w,c in out.items()if c}
 bad=0
 for a,b,c in product(range(4),repeat=3):
  if(a,b)in rules and(b,c)in rules:
   pp={}
   for w,co in rules[a,b].items():pp[w+(c,)]=pp.get(w+(c,),K.zero)+co
   for w,co in rules[b,c].items():pp[(a,)+w]=pp.get((a,)+w,K.zero)-co
   if nf(pp):bad+=1
 if not bad:success.append(order);print('PBW_ORDER_PASS',order,flush=True)
print('POSSIBLE_INVERSION_ORDERS',possible,'SUCCESS',success,flush=True);Path('work/1445_lambda3_rational_generic_sample_PBW_report.json').write_text(json.dumps({'possible_orders':possible,'PBW_orders':success,'scope':'OneTzerocandidateonly'},indent=2)+'\n')
