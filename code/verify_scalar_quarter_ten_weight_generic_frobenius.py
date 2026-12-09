"""Generic quadratic Frobenius dual from explicit finite quotient minors;Koszulity is not asserted."""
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
witness=json.loads((ROOT/'research_inputs/scalar_quarter_ten_weight_generic_frobenius_pivots.json').read_text());reports=[]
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
# Select generic basis rows; each selected determinant is audited as a rational function.
rs=witness['apolar3_rows'];B3=M3.extract(list(rs),list(range(4)));det3=B3.det();print('APOLAR3_BASIS',rs,'DET',s.factor(K.to_sympy(det3)),flush=True);Q3=M3*B3.inv();q3=Q3.to_list()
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
print('G3 BUILT',flush=True)
for name,G,expected in [('G3',G3,20)]:
 rec=witness['relation_minors'][0];cols=rec['columns'];rsel=rec['rows'];assert len(cols)==expected and len(rsel)==expected;det=G.extract(list(rsel),list(cols)).det();print(name,'RANK',expected,'MINOR',s.factor(K.to_sympy(det)),flush=True);reports.append({'degree':3,'rank':20,'rows':list(rsel),'columns':list(cols),'minor':str(K.to_sympy(det))})
M4=[]
for rr in rs:
 k,c=divmod(rr,4);a,b=pairs[k]
 for d in range(4):M4.append([ww[64*a+16*b+4*c+d]+ww[64*b+16*a+4*c+d]])
M4=DomainMatrix.from_list(M4,K);r4=witness['apolar4_row'];det4=M4.to_list()[r4][0];Q4=M4.scalarmul(one/det4);q4=Q4.to_list();print('APOLAR4_BASIS',r4,'DET',s.factor(K.to_sympy(det4)),flush=True)
rows=[]
for a in range(6):
 for j in range(10):
  row=[zero]*16
  for b,c in product(range(4),repeat=2):
   val=EE[4*b+c][j]
   if val:
    for k in range(4):row[4*k+c]+=val*q3[4*a+b][k]
  rows.append(row)
G4=DomainMatrix.from_list(rows,K);assert(G4*M4).is_zero_matrix
rec=witness['relation_minors'][1];cols=rec['columns'];rsel=rec['rows'];assert len(cols)==15 and len(rsel)==15;det=G4.extract(list(rsel),list(cols)).det();print('G4 RANK15 MINOR',s.factor(K.to_sympy(det)),flush=True);reports.append({'degree':4,'rank':15,'rows':list(rsel),'columns':list(cols),'minor':str(K.to_sympy(det))})
rows=[]
for a in range(4):
 for j in range(10):
  row=[zero]*4
  for b,c in product(range(4),repeat=2):row[c]+=EE[4*b+c][j]*q4[4*a+b][0]
  rows.append(row)
G5=DomainMatrix.from_list(rows,K);rec=witness['relation_minors'][2];cols=rec['columns'];rsel=rec['rows'];assert len(cols)==4;det=G5.extract(list(rsel),list(cols)).det();print('G5 RANK4 MINOR',s.factor(K.to_sympy(det)),flush=True);reports.append({'degree':5,'rank':4,'rows':list(rsel),'columns':list(cols),'minor':str(K.to_sympy(det))})
assert all(s.cancel(s.sympify(rec['minor'])-s.sympify(got['minor']))==0 for rec,got in zip(witness['relation_minors'],reports))
assert all(K.from_sympy(s.sympify(rec['minor']))!=K.zero for rec in reports)
report={'status':'PASS','scope':'The generic ten-weight candidate over Q(i)(u),and its base changes away from the recorded nonzero minors.','coefficient_field':'Q(i)(u)','quadratic_dual_dimensions':[1,4,6,4,1,0],'relation_quotient_ranks':[20,15,4],'apolar3_basis_rows':rs,'apolar3_basis_minor':str(K.to_sympy(det3)),'apolar4_basis_row':r4,'apolar4_basis_minor':str(K.to_sympy(det4)),'relation_minors':reports,'method':'Explicit quadratic relation matrices in successive apolar quotient bases;nonzero exact minors and explicit quotient maps bound both ranks.','limitations':['The recorded minor zero loci require other charts;they are not automatically nonregular points.','Quadratic Frobenius does not imply Koszul. Generic and specialized AS regularity remain unproved.']}
(ROOT/'certificates/scalar_quarter_ten_weight_generic_frobenius_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: generic quadratic dual has dimensions14641 and nondegenerate apolar Frobenius pairings;Koszulity not asserted')
