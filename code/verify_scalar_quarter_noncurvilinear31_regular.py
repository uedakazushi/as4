"""A rigid scalar-quarter PBW algebra with a square-zero length-three local base."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'noncurvilinear31');values={2:1,5:2,8:-2,9:-2,10:1,12:1,16:1};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(D['symbols'])});Z=D['frame'];W=Z*C*Z.T;R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel)
# New generators are x=a+2b,y=b,z=c+b,d=d;columns are their old coordinates.
P=s.Matrix([[1,0,0,0],[2,1,1,0],[0,0,1,0],[0,0,0,1]]);Q=s.kronecker_product(P.inv(),P.inv());W=(Q*W*Q.T).applyfunc(s.expand);R=(Q*R).applyfunc(s.expand)
relations=[{(2,1):1,(1,2):-1,(1,1):-s.I},{(0,1):1,(1,0):-1,(1,2):-s.I,(2,1):-s.I},{(0,2):1,(2,0):-1,(2,2):-s.I},{(3,1):1,(1,3):-s.I},{(3,2):1,(2,3):-s.I,(1,3):2},{(3,0):1,(0,3):-s.I,(2,3):4,(1,3):4*s.I}]
RS=s.zeros(16,6)
for j,pp in enumerate(relations):
 for(a,b),co in pp.items():RS[4*a+b,j]=co
assert RS.rank()==R.rank()==s.Matrix.hstack(RS,R).rank()==6
order=(1,2,0,3);key=lambda w:tuple(order.index(j)for j in w);words2=list(product(range(4),repeat=2));ordered=sorted(words2,key=key,reverse=True);cols=[words2.index(w)for w in ordered];K=s.QQ_I;ech,piv=DomainMatrix.from_Matrix(RS.T[:,cols]).convert_to(K).rref();leads=[ordered[j]for j in piv];assert set(leads)=={(a,b)for a,b in words2 if order.index(a)>order.index(b)};rules={leads[j]:{ordered[k]:-co for k,co in enumerate(row)if co and k!=piv[j]}for j,row in enumerate(ech.to_list())}
def nf(pp):
 pp={w:c for w,c in pp.items()if c};out={}
 while pp:
  w=max(pp,key=key);co=pp.pop(w);hit=next((j for j in range(len(w)-1)if w[j:j+2]in rules),None)
  if hit is None:out[w]=out.get(w,K.zero)+co
  else:
   for rr,c in rules[w[hit:hit+2]].items():
    ww=w[:hit]+rr+w[hit+2:];cc=pp.get(ww,K.zero)+co*c
    if cc:pp[ww]=cc
    else:pp.pop(ww,None)
 return {w:c for w,c in out.items()if c}
critical=[]
for a,b,c in product(range(4),repeat=3):
 if(a,b)in rules and(b,c)in rules:
  pp={}
  for w,co in rules[a,b].items():pp[w+(c,)]=pp.get(w+(c,),K.zero)+co
  for w,co in rules[b,c].items():pp[(a,)+w]=pp.get((a,)+w,K.zero)-co
  assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4
words=list(product(range(4),repeat=4));coeff={w:W[4*w[0]+w[1],4*w[2]+w[3]]for w in words};assert all(s.expand(coeff[w]+s.I*coeff[w[1:]+w[:1]])==0 for w in words);left=s.Matrix([[coeff[(a,)+w]for w in product(range(4),repeat=3)]for a in range(4)]);right=s.Matrix([[coeff[w+(a,)]for a in range(4)]for w in product(range(4),repeat=3)]);assert W.rank()==6 and left.rank()==right.rank()==4
# The symmetric image is Sym^2<y,z> + d<x,y,z>.
SP=s.Matrix([[RS[5,j],RS[6,j]+RS[9,j],RS[10,j],RS[3,j]+RS[12,j],RS[7,j]+RS[13,j],RS[11,j]+RS[14,j]]for j in range(6)]);assert SP.det()!=0
# Every graded automorphism preserves the unique length-three and simple components.
# The normal d-line then forces the base change to commute with sigma.
sigma=s.Matrix([[s.I,0,0],[-4*s.I,s.I,-2],[-4,0,s.I]]);nil=sigma-s.I*s.eye(3);assert nil.rank()==2 and(nil*nil).rank()==1 and nil**3==s.zeros(3);L=s.Matrix([[0,0,0],[0,0,1],[2,0,0]]);assert L*sigma==sigma*L
mm=s.symbols('m:9');M=s.Matrix(3,3,mm);eq=list(M*sigma-sigma*M);linear=s.linear_eq_to_matrix(eq,mm)[0];assert len(linear.nullspace())==3
A,B,F,Dd=s.symbols('A B F D');central=s.Matrix([[A,0,0],[B,A,F],[2*F,0,A]]);assert central*sigma==sigma*central and s.factor(central.det())==A**3
P=s.diag(central,1);image=s.kronecker_product(P,P)*RS[:,2];red={}
for(a,b),co in zip(words2,image):
 if not co:continue
 if(a,b)in rules:
  for ww,cc in rules[a,b].items():red[ww]=s.expand(red.get(ww,0)+co*K.to_sympy(cc))
 else:red[a,b]=s.expand(red.get((a,b),0)+co)
red={w:s.expand(co)for w,co in red.items()if s.expand(co)!=0};assert red=={(1,1):s.expand(s.I*(F**2-A*B))}
f=s.Symbol('f');P=s.Matrix([[A,0,0,0],[A*f*f,A,A*f,0],[2*A*f,0,A,0],[0,0,0,Dd]]);Q=s.kronecker_product(P,P);assert(Q*W*Q.T-A**3*Dd*W).applyfunc(s.expand)==s.zeros(16)
report={'status':'PASS','scope':'Existence and full graded automorphisms of the scalar-quarter algebra with noncurvilinear3+1 base.','canonical_free_kernel_coordinates':{str(j):str(c)for j,c in values.items()},'clean_generator_change':'x=a+2b,y=b,z=c+b,d=d','relations':[[str(RS[i,j])for i in range(16)]for j in range(6)],'PBW_order':'y<z<x<d','all_critical_words':[list(w)for w in critical],'top_pairing_ranks':[1,4,6,4,1],'symmetric_projection':'y^2,yz,z^2,xd,yd,zd','normal_generator':'d','normal_generator_action':[[str(c)for c in sigma.row(j)]for j in range(3)],'graded_automorphism_group':'Gm^2 x Ga','automorphisms':'(x,y,z,d)->(A*(x+2*f*z+f^2*y),A*y,A*(z+f*y),D*d)','limitations':['Full projection coverage is verified separately.','Independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_noncurvilinear31_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: rigid noncurvilinear3+1 Jordan PBW algebra,AS-regular4,Nak+iI,fullAutGm^2xGa')
