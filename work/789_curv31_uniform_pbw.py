import sys,json,sympy as s
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');u,beta=s.symbols('u beta');K=s.QQ_I.frac_field(u,beta);x=-2*u*(u+1);w=-4*u/(2*u+1);values={4:-2*u,5:u,8:w,9:s.factor(w-4*u-2*x),10:x,11:1,13:beta,16:-1};C=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);leads=[(3,0),(3,1),(3,2),(0,1),(0,2),(1,2)];rows=[4*a+b for a,b in leads];A=R[rows,:];det=s.factor(A.det());print('LEADING_DETERMINANT',det,flush=True);G=(R*A.inv()).applyfunc(s.cancel);assert G[rows,:]==s.eye(6);order=(2,1,0,3);key=lambda ww:tuple(order.index(j)for j in ww);words=list(product(range(4),repeat=2));rules={}
for j,lm in enumerate(leads):
 rr={ww:-K.from_sympy(G[4*ww[0]+ww[1],j])for ww in words if ww!=lm and G[4*ww[0]+ww[1],j]!=0};assert all(key(ww)<key(lm)for ww in rr);rules[lm]=rr
print('RULES_READY',flush=True)
def nf(pp):
 pp={w:c for w,c in pp.items()if c};out={}
 while pp:
  ww=max(pp,key=key);co=pp.pop(ww);hit=next((j for j in range(len(ww)-1)if ww[j:j+2]in rules),None)
  if hit is None:out[ww]=out.get(ww,K.zero)+co
  else:
   for rr,c in rules[ww[hit:hit+2]].items():
    word=ww[:hit]+rr+ww[hit+2:];cc=pp.get(word,K.zero)+co*c
    if cc:pp[word]=cc
    else:pp.pop(word,None)
 return {w:c for w,c in out.items()if c}
critical=[]
for a,b,c in product(range(4),repeat=3):
 if(a,b)in rules and(b,c)in rules:
  pp={}
  for ww,co in rules[a,b].items():pp[ww+(c,)]=pp.get(ww+(c,),K.zero)+co
  for ww,co in rules[b,c].items():pp[(a,)+ww]=pp.get((a,)+ww,K.zero)-co
  assert not nf(pp);critical.append((a,b,c))
report={'status':'PASS','domain':'u*(2u+1)!=0,beta arbitrary','leading_determinant':str(det),'rules':[{'lead':list(lm),'rhs':[(list(ww),str(K.to_sympy(co)))for ww,co in rr.items()]}for lm,rr in rules.items()],'critical_words':[list(w)for w in critical]};Path('work/789_curv31_uniform_pbw_report.json').write_text(json.dumps(report,indent=2)+'\n');print('CURV31_UNIFORM_FOUR_DIAMONDS_PASS',len(critical),flush=True)
