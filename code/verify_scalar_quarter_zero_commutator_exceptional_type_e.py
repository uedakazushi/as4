import sympy as s,json
from itertools import product,permutations
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1]
x=s.Symbol('x');F=s.QQ.alg_field_from_poly(s.Poly(x**4-x*x+1,x),alias='xi');xi=F.unit;ii=xi**3;om=xi**4;one=F.one;zero=F.zero
words3=list(product(range(3),repeat=3));idx3={w:j for j,w in enumerate(words3)};words4=list(product(range(4),repeat=4));idx4={w:j for j,w in enumerate(words4)}
def fmt(v):
 a=list(v.to_list());a=[F.dom.zero]*(4-len(a))+a;a3,a2,a1,a0=a
 return str(s.expand(s.Rational(a0)+s.Rational(a2)+s.Rational(a2)*s.Symbol('omega')+s.Rational(a3)*s.I-s.Rational(a1)*s.I*s.Symbol('omega')))
reports=[]
for label,theta in[('T14',om),('T15',om**2)]:
 f=[zero]*27
 terms={(0,1,0):one,(1,0,1):one,(2,1,0):one,(1,2,1):one,(2,1,2):one,(0,2,1):theta,(2,0,2):theta,(0,2,0):theta**2,(1,0,2):theta**2}
 for w,v in terms.items():f[idx3[w]]=v
 L=DomainMatrix([[f[idx3[(a,b,c)]]for a in range(3)]for b in range(3)for c in range(3)],(9,3),F);R=DomainMatrix([[f[idx3[(a,b,c)]]for c in range(3)]for a in range(3)for b in range(3)],(9,3),F);rows=list(R.transpose().rref()[1]);Theta=(R.extract(rows,list(range(3))).inv()*L.extract(rows,list(range(3)))).transpose();assert(R*Theta.transpose())==L;sig=Theta.inv().scalarmul(ii);nu=Theta
 def kron3(P):
  pp=P.to_list();return [[pp[a][c]*pp[b][d]for c in range(3)for d in range(3)]for a in range(3)for b in range(3)]
 RR=(DomainMatrix(kron3(sig),(9,9),F)*L).to_list();LL=L.to_list()
 lrows=list(L.transpose().rref()[1]);LT=L.extract(lrows,list(range(3))).inv()*DomainMatrix(RR,(9,3),F).extract(lrows,list(range(3)));assert L*LT==DomainMatrix(RR,(9,3),F)
 # Full scalar-cyclic top from the given cubic.
 w4=[zero]*256
 for www,co in terms.items():
  ww=(3,)+www
  for k in range(4):w4[idx4[ww]]+=(-ii)**k*co;ww=ww[-1:]+ww[:-1]
 R4=[[zero]*6 for _ in range(16)]
 for a in range(3):
  for b in range(3):
   for j in range(3):R4[4*a+b][j]=LL[3*a+b][j]
 ss=sig.to_list()
 for j in range(3):
  R4[12+j][3+j]=one
  for a in range(3):R4[4*a+3][3+j]=-ss[a][j]
 RD=DomainMatrix(R4,(16,6),F);top=DomainMatrix([w4[16*j:16*(j+1)]for j in range(16)],(16,16),F);assert top.rank()==6
 prow=list(RD.transpose().rref()[1]);assert RD*RD.extract(prow,list(range(6))).inv()*top.extract(prow,list(range(16)))==top
 for ww in words4:assert w4[idx4[ww[-1:]+ww[:-1]]]+ii*w4[idx4[ww]]==zero
 sp=[[R4[4*a+b][j]+R4[4*b+a][j]for j in range(6)]for a,b in[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]];assert DomainMatrix(sp,(6,6),F).det()!=zero
 ws={tuple(ww.count(j)for j in range(4))for ww,v in zip(words4,w4)if v!=zero};repeat=ws-{(1,1,1,1)};assert len(repeat)==6 and all(w[3]==1 for w in ws)
 aut=[]
 for perm in permutations(range(3)):
  for a,b in product(range(3),repeat=2):
   ds=[om**a,om**b,one];ff=[zero]*27
   for www,co in terms.items():target=tuple(perm[j]for j in www);ff[idx3[target]]+=co*s.prod([ds[j]for j in target])
   j=next(j for j,v in enumerate(f)if v!=zero);scale=ff[j]/f[j]
   if scale!=zero and all(v==scale*u for u,v in zip(f,ff)):aut.append({'permutation':perm,'diagonal':[a,b,0]})
 print(label,'THETA',[[fmt(v)for v in row]for row in Theta.to_list()],'AUT',aut,flush=True)
 reports.append({'label':label,'Nakayama_base':[[fmt(v)for v in row]for row in Theta.to_list()],'sigma':[[fmt(v)for v in row]for row in sig.to_list()],'aut_lifts':aut,'top_repeated_weights':list(map(list,repeat))})
(ROOT/'certificates/scalar_quarter_zero_commutator_exceptional_type_e_certificate.json').write_text(json.dumps({'status':'PASS','scope':'Two explicit scalar-quarter c0 AS4 Ore extensions of the three-generator exceptional T14/T15 algebras;full automorphism groups;not yet exhaustive for the six-weight triangle locus.','claim_status':'proof_written;independent audit pending;novelty unsearched','literature':'Iyudu-Shkarin,Potential algebras with few generators,Theorem1.7,T14/T15;primary table inspected 2026-10-28.','representatives':reports,'limitations':['Exhaustiveness of the triangle locus,higher supports,other base geometries and global classification remain open.']},indent=2)+'\n')
print('PASS: two explicit Type E Ore extensions,scalar tops,c0,four base points and full monomial automorphism groups')
