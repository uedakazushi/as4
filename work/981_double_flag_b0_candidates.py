import sys,json
from itertools import product,permutations
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(True,'double3_flag_b_eps0');v=D['symbols'];Z=D['frame'];K=s.QQ_I;cases=[('front0',{0:1,1:1,5:1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)})]
for eps in(1,-1):
 for ee in(0,1):cases.append(('front1_sign'+str(eps)+'_epsilon'+str(ee),{0:1,4:1,7:eps*s.I/2,9:ee,10:-2,11:eps*2*s.I,13:1}))
cases.append(('front2',{0:1,7:1,10:-1,11:2,13:1}));reports=[]
print('WEIGHT_DETS',s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(1,0,9,11)]).det(),s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(4,0,13,9)]).det(),flush=True)
for name,values in cases:
 C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(v)}).applyfunc(s.expand);SS=C[:6,:6];assert SS.det()!=0 and(C[6:,6:]-C[6:,:6]*SS.inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));rank=DomainMatrix.from_Matrix(M).convert_to(K).rank();print(name,'A3',64-rank,flush=True);pbw=None;rules_out=None
 if rank==44:
  orders=[(1,0,3,2),(3,1,0,2),(1,3,0,2)]+[o for o in permutations(range(4))if o not in((1,0,3,2),(3,1,0,2),(1,3,0,2))]
  for order in orders:
   key=lambda word:tuple(order.index(a)for a in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];rows=[4*a+b for a,b in leads];Q=R[rows,:]
   if Q.det()==0:continue
   G=(R*Q.inv()).applyfunc(s.expand);rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
   if not all(key(word)<key(lm)for lm,rr in rules.items()for word in rr):continue
   def nf(pp):
    pp={word:co for word,co in pp.items()if co};out={}
    while pp:
     word=max(pp,key=key);co=pp.pop(word);pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
     if pos is None:out[word]=out.get(word,K.zero)+co
     else:
      for rr,cc in rules[word[pos:pos+2]].items():
       ww=word[:pos]+rr+word[pos+2:];new=pp.get(ww,K.zero)+co*cc
       if new:pp[ww]=new
       else:pp.pop(ww,None)
    return{word:co for word,co in out.items()if co}
   crit=[]
   for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
     pp={}
     for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),K.zero)+co
     for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,K.zero)-co
     assert not nf(pp);crit.append((a,b,c))
   assert len(crit)==4;pbw=order;rules_out={str(lm):{str(word):str(K.to_sympy(co))for word,co in rr.items()}for lm,rr in rules.items()};print(name,'PBW',order,'RULES',rules_out,flush=True);break
 dims=None
 if rank==44 and pbw is None:
  rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,7);print(name,'EXACT_HILBERT',dims,flush=True)
 W=(Z*C*Z.T).applyfunc(s.expand);L=s.Matrix([[W[4*a+word[0],4*word[1]+word[2]]for word in product(range(4),repeat=3)]for a in range(4)]);_,piv=DomainMatrix.from_Matrix(L).convert_to(K).rref();det=s.expand(L[:,list(piv)].det())if len(piv)==4 else 0;print(name,'LEFT_TOP_RANK_MINOR',len(piv),det,flush=True);reports.append({'case':name,'values':{str(j):str(co)for j,co in values.items()},'A3':64-rank,'PBW_order':pbw,'rules':rules_out,'hilbert':dims,'left_minor_columns':list(piv),'left_minor':str(det)})
Path('work/981_double_flag_b0_candidate_report.json').write_text(json.dumps(reports,indent=2)+'\n')
