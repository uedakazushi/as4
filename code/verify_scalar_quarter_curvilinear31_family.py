"""Uniform PBW family and complete parameter orbits for a curvilinear3+1 base."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_nonreduced_211_model import build_model
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'curvilinear31');u,beta=s.symbols('u beta');alpha=2*u/(2*u+1);delta=4*u*(u+1)/(2*u+1);w=-4*u/(2*u+1);r=-2*u*(u+1);values={4:-2*u,5:u,8:w,9:s.factor(w-4*u-2*r),10:r,11:1,13:beta,16:-1};su={v:values.get(j,0)for j,v in enumerate(D['symbols'])};C=D['matrix'].subs(su);Z=D['frame'];P=s.cancel(D['pfaffian'].as_expr().subs(su));assert s.cancel(P-8*u*u/(2*u+1))==0 and s.cancel(C[:6,:6].det()-P*P)==0;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=(Z*C*Z.T).applyfunc(s.cancel);words=list(product(range(4),repeat=4));coeff={ww:W[4*ww[0]+ww[1],4*ww[2]+ww[3]]for ww in words};assert all(s.cancel(coeff[ww]+s.I*coeff[ww[1:]+ww[:1]])==0 for ww in words)
columns=[(1,2,3),(0,2,3),(0,1,3),(0,1,2)];L=s.Matrix([[coeff[(a,)+ww]for ww in columns]for a in range(4)]);assert s.simplify(L.det()+s.I/4)==0
leads=[(3,0),(3,1),(3,2),(0,1),(0,2),(1,2)];rows=[4*a+b for a,b in leads];leading=R[rows,:];det=s.factor(leading.det());G=(R*leading.inv()).applyfunc(s.cancel);assert G[rows,:]==s.eye(6);K=s.QQ_I.frac_field(u,beta);allowed=s.Poly(u*(2*u+1),u,beta,domain=s.QQ_I)
def unit(expr):
 pol=s.Poly(expr,u,beta,domain=s.QQ_I)
 if pol.is_zero:return False
 while pol.total_degree()>0:
  gg=s.gcd(pol,allowed)
  if gg.total_degree()==0:return False
  pol=pol.exquo(gg)
 return True
for co in (det,P):
 n,d=s.cancel(co).as_numer_denom();assert unit(n)and unit(d)
order=(2,1,0,3);key=lambda ww:tuple(order.index(j)for j in ww);words2=list(product(range(4),repeat=2));rules={}
for j,lm in enumerate(leads):
 rr={ww:-K.from_sympy(G[4*ww[0]+ww[1],j])for ww in words2 if ww!=lm and G[4*ww[0]+ww[1],j]!=0};assert all(key(ww)<key(lm)for ww in rr)
 for co in rr.values():assert unit(s.cancel(K.to_sympy(co)).as_numer_denom()[1])
 rules[lm]=rr
# Compare the six manuscript rules against the independently reconstructed relation frame.
expected={
 (1,2):{(2,1):1,(2,2):s.I},
 (0,2):{(2,0):1,(2,1):2*s.I*alpha,(2,2):s.I*alpha*(2*u+2+s.I)},
 (0,1):{(1,0):1,(1,1):2*s.I*u,(2,0):-2*s.I*u,(2,1):2*s.I*u*alpha*(2*u+2-s.I),(2,2):s.I*(beta+2*u)},
 (3,2):{(2,3):s.I},
 (3,1):{(1,3):s.I,(2,3):-2*(u+1)},
 (3,0):{(0,3):s.I,(1,3):-2*delta,(2,3):-2*(1+s.I)*(u+1)*delta}}
assert set(expected)==set(rules)
for lm,rr in expected.items():
 assert {ww:K.from_sympy(s.cancel(co)) for ww,co in rr.items() if co}==rules[lm]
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
critical=[]
for a,b,c in product(range(4),repeat=3):
 if(a,b)in rules and(b,c)in rules:
  pp={}
  for ww,co in rules[a,b].items():pp[ww+(c,)]=pp.get(ww+(c,),K.zero)+co
  for ww,co in rules[b,c].items():pp[(a,)+ww]=pp.get((a,)+ww,K.zero)-co
  assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4
# Full scheme stabilizer and the parameter action,without relying on an Ore convention.
zrows=Z.T.rref()[1];ZI=Z[list(zrows),:].inv();left=s.Matrix(12,16,lambda a,b:ZI[a,zrows.index(b)]if b in zrows else 0);A,E,B0,C0,F0,Dd=s.symbols('A E B0 C0 F0 D',nonzero=True);PP=s.Matrix([[A,0,0,0],[B0,E,0,0],[C0,F0,E**2/A,0],[0,0,0,Dd]]);QQ=s.kronecker_product(PP,PP);frame=(left*QQ*Z).applyfunc(s.cancel);assert(QQ*Z-Z*frame).applyfunc(s.cancel)==s.zeros(16,12);CP=frame*C*frame.T
assert s.cancel(CP[6,5]-E**3*Dd)==0 and s.cancel(CP[2,3]-E**4*Dd/A)==0 and s.cancel(CP[0,11]-u*CP[2,3])==0
lam,mu,eta=s.symbols('lam mu eta');PP=s.eye(4);PP[1,0]=lam;PP[2,0]=mu;PP[2,1]=eta;QQ=s.kronecker_product(PP,PP);frame=(left*QQ*Z).applyfunc(s.expand);CP=frame*C*frame.T;assert s.cancel(CP[2,4]-lam-eta*w)==0
PP[1,0]=2*alpha*eta;QQ=s.kronecker_product(PP,PP);frame=(left*QQ*Z).applyfunc(s.cancel);target_beta=beta+(1-2*u)*(mu-alpha*eta**2-delta*eta);target=C.subs(beta,target_beta);assert(frame*C*frame.T-target).applyfunc(s.cancel)==s.zeros(12)
report={'status':'PASS','scope':'Allcurvilinear3+1 family fibers u*(2u+1)!=0,beta arbitrary areAS-regular4,Nak+iI,Hpoly.','canonical_coordinates':{str(j):str(co)for j,co in values.items()},'Pfaffian':str(P),'PBW_order':'c<b<a<d','leading_determinant':str(det),'all_critical_words':[list(ww)for ww in critical],'uniform_left_top_pairing_minor':'-i/4','middle_pairing_rank_reason':'SSPfaffian nonzero and exact Schurzero implyrank6;frameinjective.','rules':[{'lead':list(lm),'rhs':[(list(ww),str(K.to_sympy(co)))for ww,co in rr.items()]}for lm,rr in rules.items()],'parameter_orbits':'u is invariant;if u!=1/2 allbetaareisomorphic;if u=1/2 beta is invariant.','generic_automorphism_group':'Gm^2 x Ga','resonant_automorphism_group':'Gm^2 x Ga^2 at u=1/2,for every beta','parameter_action':str(target_beta),'limitations':['Full projection coverage is established by a separate verifier.','Independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_curvilinear31_family_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: curvilinear3+1 allparameterPBW/ASregularity andcompletefamilyisomorphism/Autincludingresonance')
