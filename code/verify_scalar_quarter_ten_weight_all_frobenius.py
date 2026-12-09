"""All-parameter quadratic Frobenius dual via two independent minor covers;Koszulity is not asserted."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);u=s.Symbol('u');z=[s.Integer(0)]*18
for j in[3,6,7,17]:z[j]=s.Integer(1)
for j,v in{14:u,15:2*u*u,12:2*u*u,2:-4*u**3,1:4*u**3,9:-1/(2*u*u),0:(1+8*u**4)/(2*u*u),11:2*u,5:2*u}.items():z[j]=v
C=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a,b]=v;C[b,a]=-v
assert all(s.cancel(q)==0 for q in C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:])
Th=(s.I*C[6:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);pairs=list(combinations(range(4),2));domain=s.QQ_I;allowed=s.Poly(u*(1+4*u**4)*(1+8*u**4),u,domain=domain)
def zero(q):return s.cancel(q)==0
def isunit(q):
 num,den=s.cancel(q).as_numer_denom()
 for v in[num,den]:
  P=s.Poly(v,u,domain=domain)
  if P.is_zero:return False
  while P.degree()>0:
   G=s.gcd(P,allowed)
   if G.degree()==0:return False
   P=P.exquo(G)
 return True

from sympy.polys.matrices import DomainMatrix
from itertools import product
reports=[]
K=s.QQ_I.frac_field(u);zero=K.zero;one=K.one
Rf=s.zeros(16,6);Ef=s.zeros(16,10)
for j,(a,b)in enumerate(pairs):
 Rf[4*a+b,j]=Rf[4*b+a,j]=s.Rational(1,2)
 Ef[4*a+b,4+j]=1;Ef[4*b+a,4+j]=-1
 for k,(c,d)in enumerate(pairs):
  Rf[4*c+d,j]+=Th[k,j];Rf[4*d+c,j]-=Th[k,j]
  Ef[4*c+d,4+j]-=2*Th[j,k];Ef[4*d+c,4+j]-=2*Th[j,k]
for j in range(4):Ef[5*j,j]=1
assert all(s.cancel(v)==0 for v in Rf.T*Ef)
M2=[[K.from_sympy(v)for v in Rf.row(j)]for j in range(16)];EE=[[K.from_sympy(v)for v in Ef.row(j)]for j in range(16)]
# Original twisted cyclic top.
DD=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());NN=s.Matrix([[s.Rational(v)for v in row]for row in DD['kernel']]);zs=[0]*18
for j in[3,6,7,17]:zs[j]=1
for j,v in{14:u,15:2*u*u,12:2*u*u,2:-4*u**3,1:4*u**3,9:-1/(2*u*u),0:(1+8*u**4)/(2*u*u),11:2*u,5:2*u}.items():zs[j]=v
CC=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),NN.T*s.Matrix(zs)):CC[a,b]=v;CC[b,a]=-v
Z=s.zeros(16,12)
for j,(a,b)in enumerate(pairs):Z[4*a+b,j]=Z[4*b+a,j]=s.Rational(1,2);Z[4*a+b,j+6]=s.I;Z[4*b+a,j+6]=-s.I
ww=[K.from_sympy(v)for v in list(Z*CC*Z.T)]
for a,b,c,d in product(range(4),repeat=4):assert K.from_sympy(s.I)*ww[64*b+16*c+4*d+a]+ww[64*a+16*b+4*c+d]==K.zero
M3=DomainMatrix.from_list([[ww[64*a+16*b+4*c+d]+ww[64*b+16*a+4*c+d]for d in range(4)]for a,b in pairs for c in range(4)],K)
rows=[]
for a in range(4):
 for j in range(10):
  row=[zero]*24
  for b,c in product(range(4),repeat=2):
   val=EE[4*b+c][j]
   if val:
    for k in range(6):row[4*k+c]+=val*M2[4*a+b][k]
  rows.append(row)
G3=DomainMatrix.from_list(rows,K);assert (G3*M3).is_zero_matrix

# Use trace coordinates on E3. They require no selected inverse minor.
records=json.loads((ROOT/'research_inputs/scalar_quarter_ten_weight_all_frobenius_minors.json').read_text());domain=s.QQ_I;D0=s.Poly(u*(1+4*u**4),u,domain=domain)
def localized_unit(expr):
 n,d=s.cancel(expr).as_numer_denom()
 for q in[n,d]:
  p=s.Poly(q,u,domain=domain)
  if p.is_zero:return False
  while p.degree()>0:
   gg=s.gcd(p,D0)
   if gg.degree()==0:return False
   p=p.exquo(gg)
 return True
m3=M3.to_list();rows=[]
for a in range(6):
 for j in range(10):
  row=[K.zero]*16
  for b,c in product(range(4),repeat=2):
   val=EE[4*b+c][j]
   if val:
    for k in range(4):row[4*k+c]+=val*m3[4*a+b][k]
  rows.append(row)
G4=DomainMatrix.from_list(rows,K);top=DomainMatrix.from_list([[K.one if a==b else K.zero]for a,b in product(range(4),repeat=2)],K);assert(G4*top).is_zero_matrix
# A global E3 basis minor,unlike the earlier artifact with an extra degree8 factor.
rs0=[22,23,4,8];minor0=K.to_sympy(M3.extract(rs0,list(range(4))).det());assert localized_unit(minor0)
proof=[]
for degree,G,rank in[(3,G3,20),(4,G4,15)]:
 rec=next(r for r in records if r['degree']==degree);polys=[];ds=[]
 for row in rec['records']:
  assert len(row['rows'])==rank and len(row['columns'])==rank
  val=G.extract(row['rows'],row['columns']).det();expr=K.to_sympy(val);assert s.cancel(expr-s.sympify(row['minor']))==0
  num,den=s.cancel(expr).as_numer_denom();assert localized_unit(den);polys.append(s.Poly(num,u,domain=domain));ds.append(str(expr));print('EXACT_MINOR_PASS',degree,len(polys),flush=True)
 assert len(polys)==2
 aa,bb,gg=s.gcdex(polys[0],polys[1]);assert aa*polys[0]+bb*polys[1]==gg and localized_unit(gg.as_expr())
 proof.append({'degree':degree,'rank':rank,'minors':rec['records'],'bezout_coefficients':[str(aa.as_expr()),str(bb.as_expr())],'unit_gcd':str(gg.as_expr())})
# In trace-dual degree3 coordinates,the four square relations already kill degree5.
G5=DomainMatrix.from_list([[EE[4*a+c][j]for c in range(4)]for a in range(4)for j in range(10)],K)
assert G5.extract([10*a+a for a in range(4)],list(range(4)))==DomainMatrix.eye(4,K).to_dense()
report={'status':'PASS','scope':'Every u!=0 with1+4u^4!=0,including the nine-weight boundary1+8u^4=0.','coefficient_field':'Q(i)(u),with all rank lower bounds proved over Q(i)[u,1/(u(1+4u^4))]','quadratic_dual_dimensions':[1,4,6,4,1,0],'relation_quotient_ranks':[20,15,4],'global_apolar3_basis_rows':rs0,'global_apolar3_unit_minor':str(minor0),'rank_certificates':proof,'method':'Two exact minors and an independently expanded polynomial Bezout identity for each of degrees3 and4;degree5 identity submatrix;full apolar quotient maps and scalar cyclic tensor.','limitations':['Finite quadratic Frobenius does not imply Koszul. AS regularity remains unproved.','The u=0 and1+4u^4=0 loci are outside this rank-six chart.']}
(ROOT/'certificates/scalar_quarter_ten_weight_all_frobenius_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: all parameters,including the nine-weight boundary;quadratic Frobenius14641;Koszulity not asserted')
