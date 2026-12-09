import sys;sys.path.insert(0,'code')
import sympy as s
from itertools import combinations,permutations,product
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_edge_eps0');Z=D['frame'];sv=D['symbols'];u=s.Symbol('u');vals={0:1,1:u,5:1,6:1,9:u,10:-1,11:-2,12:(1-u)/u};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.cancel);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);print('SS',s.factor(C[:6,:6].det()),flush=True)
P=s.Matrix([[1,1,0,0],[1,-1,0,0],[0,0,1,0],[0,0,0,1]]);R=(s.kronecker_product(P,P)*R).applyfunc(s.cancel).applyfunc(s.expand)
K=s.QQ_I.frac_field(u)
for order in permutations(range(4)):
 key=lambda word:tuple(order.index(j)for j in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];lr=[4*a+b for a,b in leads];det=s.factor(R[lr,:].det())
 if det==0:continue
 G=(R*R[lr,:].inv()).applyfunc(s.cancel);rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
 if not all(key(word)<key(lm)for lm,rr in rules.items()for word in rr):continue
 def nf(pp):
  out={}
  while pp:
   word=max(pp,key=key);co=pp.pop(word)
   if not co:continue
   pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
   if pos is None:out[word]=out.get(word,K.zero)+co
   else:
    for rr,cc in rules[word[pos:pos+2]].items():
     ww=word[:pos]+rr+word[pos+2:];value=pp.get(ww,K.zero)+co*cc
     if value:pp[ww]=value
     else:pp.pop(ww,None)
  return {w:co for w,co in out.items()if co}
 bad=[]
 for a,b,c in product(range(4),repeat=3):
  if(a,b)in rules and(b,c)in rules:
   pp={}
   for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),K.zero)+co
   for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,K.zero)-co
   nn=nf(pp)
   if nn:bad.append((a,b,c,nn))
 print('ORDER',order,'DET',det,'BAD',str(bad)[:1000],flush=True)
 if not bad:print('PBW_RULES',rules,flush=True)

from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
K=GaussianUnivariateField(u);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('GENERIC_H',dims,flush=True)
