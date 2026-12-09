import sys,json
from pathlib import Path
from itertools import product,permutations
import sympy as s
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
D=import_module('830_planar_model').model('planar_double211');t=s.Symbol('t');C=D['matrix'].subs({v:{1:-s.Rational(1,2),2:s.Rational(1,2),4:1,5:-1,6:1,15:1,17:1}.get(j,0)for j,v in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);words2=list(product(range(4),repeat=2));K=s.QQ_I.frac_field(t)
for j in range(6):print('R',j,[(ww,str(R[4*ww[0]+ww[1],j]))for ww in words2 if R[4*ww[0]+ww[1],j]!=0],flush=True)
passing=[]
for order in permutations(range(4)):
 leads=[(a,b)for a,b in words2 if order.index(a)>order.index(b)];rows=[4*a+b for a,b in leads];LL=R[rows,:]
 if LL.det()==0:continue
 G=(R*LL.inv()).applyfunc(s.cancel);key=lambda ww:tuple(order.index(j)for j in ww);rules={lm:{ww:K.from_sympy(-G[4*ww[0]+ww[1],j])for ww in words2 if ww!=lm and G[4*ww[0]+ww[1],j]!=0}for j,lm in enumerate(leads)}
 if not all(key(ww)<key(lm)for lm,rr in rules.items()for ww in rr):continue
 def nf(pp):
  pp={ww:co for ww,co in pp.items()if co};out={}
  while pp:
   ww=max(pp,key=key);co=pp.pop(ww);hit=next((j for j in range(len(ww)-1)if ww[j:j+2]in rules),None)
   if hit is None:out[ww]=out.get(ww,K.zero)+co
   else:
    for rr,c in rules[ww[hit:hit+2]].items():
     word=ww[:hit]+rr+ww[hit+2:];cc=pp.get(word,K.zero)+co*c
     if cc:pp[word]=cc
     else:pp.pop(word,None)
  return {ww:co for ww,co in out.items()if co}
 bad=[]
 for a,b,c in product(range(4),repeat=3):
  if(a,b)in rules and(b,c)in rules:
   pp={}
   for ww,co in rules[a,b].items():pp[ww+(c,)]=pp.get(ww+(c,),K.zero)+co
   for ww,co in rules[b,c].items():pp[(a,)+ww]=pp.get((a,)+ww,K.zero)-co
   if nf(pp):bad.append((a,b,c))
 print('ORDER',order,'BAD',bad,'DET',s.factor(LL.det()),flush=True)
 if not bad:passing.append(order)
print('PBW_PASSING',passing,flush=True)
