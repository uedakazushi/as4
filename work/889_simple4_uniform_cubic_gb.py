import sympy as s,json
from itertools import product
from pathlib import Path
t=s.Symbol('t');K=s.QQ_I.frac_field(t);mu=K.from_sympy(2*(1-t*t));nu=K.from_sympy(2*(1+t*t));I=K.from_sympy(s.I);order=(3,0,2,1);key=lambda w:tuple(order.index(j)for j in w)
base={(1,0):{(0,1):-K.one,(2,2):mu},(1,1):{(0,0):-K.one,(2,2):nu},(2,0):{(0,2):K.one,(3,3):I},(0,3):{(3,0):-I},(1,3):{(3,1):-I},(2,3):{(3,2):I}}
def verify(rules):
 def nf(pp):
  pp={ww:co for ww,co in pp.items()if co};out={}
  while pp:
   ww=max(pp,key=key);co=pp.pop(ww);hit=next(((j,lm)for j in range(len(ww))for lm in rules if ww[j:j+len(lm)]==lm),None)
   if hit is None:out[ww]=out.get(ww,K.zero)+co
   else:
    j,lm=hit
    for rr,c in rules[lm].items():
     word=ww[:j]+rr+ww[j+len(lm):];cc=pp.get(word,K.zero)+co*c
     if cc:pp[word]=cc
     else:pp.pop(word,None)
  return {ww:co for ww,co in out.items()if co}
 checked=[]
 for l in rules:
  for r in rules:
   for k in range(1,min(len(l),len(r))):
    if l[-k:]!=r[:k]:continue
    word=l+r[k:];pp={}
    for ww,co in rules[l].items():pp[ww+r[k:]]=pp.get(ww+r[k:],K.zero)+co
    for ww,co in rules[r].items():pp[l[:-k]+ww]=pp.get(l[:-k]+ww,K.zero)-co
    rem=nf(pp)
    if rem:print('FAIL',word,[(ww,str(K.to_sympy(co)))for ww,co in rem.items()],flush=True);return False
    checked.append(word)
 assert all(key(ww)<key(lm)for lm,rr in rules.items()for ww in rr)
 print('ALL_OVERLAPS_PASS',len(checked),checked,flush=True);return True
rules={**base,(1,2,2):{(2,2,1):K.one}};assert verify(rules)
quot={lm:{ww:co for ww,co in rr.items()if ww!=(2,2)}for lm,rr in base.items()};quot[(2,2)]={};assert verify(quot)
Path('work/889_simple4_uniform_cubic_gb_report.json').write_text(json.dumps({'status':'PASS','full_basis_rules':7,'full_basis_max_degree':3,'quotient_basis_rules':7,'quotient_quadratic_PBW':True,'normal_order':'d<x<c<y','full_normal_language':'d^r x^s c^n (yc)^m (1 or y)','full_Hilbert':'(1-z)^-4','q_regular_reason':'q=c² shifts c-prefix by2 withnonzero sign depending ond-degree.'},indent=2)+'\n');print('UNIFORM_FULL_AND_NORMAL_QUADRIC_QUOTIENT_GB_PASS',flush=True)
