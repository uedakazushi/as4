import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
src=json.load(open('work/285_universal_squarefree_pf.json'));c=s.symbols('c:18');groups={}
for r in src['pf8']:groups.setdefault(tuple(r['weight']),[]).append(s.Poly(s.sympify(r['pfaffian']),*c,domain=s.QQ))
out=[];short=[]
for wt,pol in groups.items():
 mons=sorted(set(m for q in pol for m in q.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
 for row,q in enumerate(pol):
  for m,coeff in q.terms():
   if coeff:data.setdefault(row,{})[mi[m]]=s.QQ.from_sympy(coeff)
 R,piv=DomainMatrix(data,(len(pol),len(mons)),s.QQ).rref();rows=R.to_list()[:len(piv)];basis=[]
 for row in rows:
  q=sum((s.QQ.to_sympy(v)*s.prod(c[k]**e for k,e in enumerate(mons[j])if e)for j,v in enumerate(row)if v),s.S.Zero);basis.append(str(q))
  if sum(v!=0 for v in row)<=20:
   fact=s.factor(q)
   if len(str(fact))<220:short.append({'weight':wt,'polynomial':str(q),'factor':str(fact)});print(wt,fact,flush=True)
 out.append({'weight':wt,'rank':len(piv),'basis':basis})
Path('work/285_universal_weight_span.json').write_text(json.dumps({'groups':out,'short_factors':short},indent=2)+'\n');print('TOTAL_RANK',sum(q['rank']for q in out),'short',len(short),flush=True)
