import sys;sys.path.insert(0,'code')
import sympy as s
from itertools import combinations,permutations,product
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda101');Z=D['frame'];sv=D['symbols'];u=s.Symbol('u');vals={1:1,2:1,3:-1,4:-s.Rational(4,3),5:-s.Rational(2,3),7:-s.Rational(2,3),8:s.Rational(8,9),10:s.Rational(2,3),11:s.Rational(1,3),12:-2,13:s.Rational(1,3)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)});R=(Z*C[:,:6]).applyfunc(s.expand);print('SS',s.factor(C[:6,:6].det()),flush=True)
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

rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();LL=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);P=s.diag(1,1,1,-1);T=LL*s.kronecker_product(P,P)*Z;CN=(T*C*T.T).applyfunc(s.expand);print('DFLIP',[(j,str(CN[a,b]))for j,(a,b)in enumerate(D['free_pairs'])if CN[a,b]!=0],flush=True)
