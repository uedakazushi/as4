import sys;sys.path.insert(0,'code')
import sympy as s
from itertools import combinations,permutations,product
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_flag_b_eps1');Z=D['frame'];sv=D['symbols'];A=s.Symbol('A');P=s.eye(4);P[3,0]=A;rows=Z.T.rref()[1];L=s.Matrix(12,16,lambda i,j:Z[list(rows),:].inv()[i,rows.index(j)]if j in rows else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);Cnew=(T*D['matrix']*T.T).applyfunc(s.expand);new=[Cnew[a,b]for a,b in D['free_pairs']];print('GA',[(j,str(s.expand(new[j]-sv[j])))for j in range(15)if s.expand(new[j]-sv[j])!=0],flush=True);print('WEIGHTS',D['weights'],flush=True)
u=s.Symbol('u');vals={0:2*u,1:1,6:2*u,7:-1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)});pf=D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(sv)});print('PF',s.factor(pf),flush=True);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);print('GRAPH',C[6:,:6]*C[:6,:6].inv(),flush=True)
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
