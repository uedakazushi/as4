import sympy as s,json
from pathlib import Path
from itertools import product
p,q=s.symbols('p q',nonzero=True);K=s.QQ_I.frac_field(p,q);order=(3,0,1,2);key=lambda w:tuple(order.index(j)for j in w)
reports=[]
for lam in(1,2):
 qq=q if lam==1 else 1/p;A=s.I/(p*qq);B=-s.I*p*qq;C=-s.I
 rules={(1,0):{(0,1):p,(3,3):1-p},(2,0):{(0,2):qq,(3,3):(1-qq)if lam==2 else 0},(2,1):{(1,2):-1/qq},(0,3):{(3,0):1/A},(1,3):{(3,1):1/B},(2,3):{(3,2):1/C}};rules={lm:{ww:K.from_sympy(s.sympify(co))for ww,co in rr.items()if co}for lm,rr in rules.items()}
 def nf(pp):
  pp={ww:co for ww,co in pp.items()if co};out={}
  while pp:
   ww=max(pp,key=key);co=pp.pop(ww);pos=next((j for j in range(len(ww)-1)if ww[j:j+2]in rules),None)
   if pos is None:out[ww]=out.get(ww,K.zero)+co
   else:
    for rr,cc in rules[ww[pos:pos+2]].items():
     word=ww[:pos]+rr+ww[pos+2:];new=pp.get(word,K.zero)+co*cc
     if new:pp[word]=new
     else:pp.pop(word,None)
  return {ww:co for ww,co in out.items()if co}
 crit=[]
 for a,b,c in product(range(4),repeat=3):
  if(a,b)in rules and(b,c)in rules:
   pp={}
   for ww,co in rules[a,b].items():pp[ww+(c,)]=pp.get(ww+(c,),K.zero)+co
   for ww,co in rules[b,c].items():pp[(a,)+ww]=pp.get((a,)+ww,K.zero)-co
   assert not nf(pp);crit.append((a,b,c))
 assert len(crit)==4;reports.append({'lambda_support':lam,'critical_words':crit,'allfour_zero':True})
print('UNIFORM_QUANTUM_WEYL_FOUR_DIAMONDS_PASS',reports,flush=True);Path('work/909_quantum_weyl_pbw_report.json').write_text(json.dumps(reports,indent=2)+'\n')
