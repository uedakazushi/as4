import json,sys,sympy as s
from pathlib import Path
from itertools import permutations,product
from sympy.polys.matrices import DomainMatrix
raw=json.loads(Path('work/687_curv211_relations_eps1.json').read_text());a0,t,beta,eps=s.symbols('a0 t beta eps');R=s.Matrix([[s.sympify(co,locals={str(x):x for x in (a0,t,beta,eps)}).subs({a0:1,t:0,beta:0})for co in rr]for rr in raw['relations']]);K=s.QQ_I
basewords=list(product(range(4),repeat=2));rows=[]
for side in (0,1):
 for rr in R.tolist():
  for a in range(4):
   row=[K.zero]*64
   for (b,c),co in zip(basewords,rr):
    if co:
     w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=K.from_sympy(co)
   rows.append(row)
print('A3_DIM',64-DomainMatrix(rows,(len(rows),64),K).rank(),flush=True)
for order in permutations(range(4)):
 ordered=sorted(basewords,key=lambda w:tuple(order.index(j)for j in w),reverse=True);cols=[basewords.index(w)for w in ordered];rr,piv=DomainMatrix.from_Matrix(R[:,cols]).convert_to(K).rref();leads=[ordered[j]for j in piv]
 if any(a==b for a,b in leads)or len({tuple(sorted(w))for w in leads})!=6:continue
 rules={leads[j]:{ordered[k]:-co for k,co in enumerate(row)if co and k!=piv[j]}for j,row in enumerate(rr.to_list())}
 def nf(pp):
  p=dict(pp);out={}
  while p:
   w=max(p,key=lambda w:tuple(order.index(j)for j in w));co=p.pop(w);hit=None
   for j in range(len(w)-1):
    if w[j:j+2]in rules:hit=j;break
   if hit is None:out[w]=out.get(w,K.zero)+co
   else:
    for v,c in rules[w[hit:hit+2]].items():
     ww=w[:hit]+v+w[hit+2:];p[ww]=p.get(ww,K.zero)+co*c
     if not p[ww]:del p[ww]
  return {w:c for w,c in out.items()if c}
 bad=[]
 for a,b,c in product(range(4),repeat=3):
  if(a,b)in rules and(b,c)in rules:
   P={}
   for w,co in rules[a,b].items():P[w+(c,)]=P.get(w+(c,),K.zero)+co
   for w,co in rules[b,c].items():P[(a,)+w]=P.get((a,)+w,K.zero)-co
   n=nf(P)
   if n:bad.append((a,b,c))
 print('ORDER',order,'LEADS',leads,'BAD',bad,flush=True)
