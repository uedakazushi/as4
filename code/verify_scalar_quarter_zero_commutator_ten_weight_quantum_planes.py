"""All quantum-plane relation planes and obstructions to degree-one Ore presentations."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);u=s.Symbol('u');z=[s.Integer(0)]*18
for j in[3,6,7,17]:z[j]=s.Integer(1)
for j,v in{14:u,15:2*u*u,12:2*u*u,2:-4*u**3,1:4*u**3,9:-1/(2*u*u),0:(1+8*u**4)/(2*u*u),11:2*u,5:2*u}.items():z[j]=v
C=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a,b]=v;C[b,a]=-v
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
minors={(0,):([0,1,4],u**5/(2*(1+4*u**4))),(1,):([0,1,3],-1/(16*u*(1+4*u**4))),(2,):([0,1,2],2*s.I*u**6/(1+4*u**4)),(3,):([0,1,2],-s.I*u**2*(1+8*u**4)/(2*(1+4*u**4))),(0,3):([0,1,2,4],4*s.I*u**12/(1+4*u**4)**3)};reports=[]
for I in[(0,),(1,),(2,),(3,),(0,1),(0,2),(0,3)]:
 cross=[k for k,(a,b)in enumerate(pairs)if(a in I)!=(b in I)];outside=[k for k in range(6)if k not in cross];sign=s.diag(*[1 if pairs[k][0]in I else-1 for k in cross]);A=sign*Th.extract(cross,cross);B=Th.extract(outside,cross)
 if I in minors:
  rows,expected=minors[I];O=B
  for k in range(1,len(cross)):O=O.col_join((B*A**k).applyfunc(s.cancel))
  assert zero(O[rows,:].det()-expected)and isunit(expected);reports.append({'partition':I,'observability_rows':rows,'unit_minor':str(expected)})
 elif I==(0,1):
  K=s.Matrix([[1/u,-1/(2*u*u)],[1,0],[1,0],[0,1]]);minor=s.cancel(B[[0,1],[0,1]].det());assert isunit(minor)
  assert all(zero(v)for v in B*K)and all(zero(v)for v in A*K-s.I*K/2)
  assert K[[2,3],:]==s.eye(2);reports.append({'partition':I,'kernel_basis':str(K),'unit_minor':str(minor),'action':'i/2 times identity','rank_one_condition':'beta^2-2*u*beta+2*u^2=0'})
 else:
  K=s.Matrix([[1,0],[0,-2*u*u],[0,-2*u*u],[0,1]]);minor=s.cancel(B[[0,1],[1,2]].det());assert isunit(minor)and all(zero(v)for v in B*K)
  V=s.Matrix([[-1,1+8*u**4],[-2*u*u,-2*u*u],[-2*u*u,-2*u*u],[1,1]])
  assert all(zero(v)for v in B*V)and all(zero(v)for v in A*V-V*s.diag(s.I/2,-s.I/2))
  assert isunit(V[[0,3],:].det())
  rank_one=[s.factor(V[0,k]*V[3,k]-V[1,k]*V[2,k])for k in range(2)];assert all(isunit(v)for v in rank_one);reports.append({'partition':I,'eigenvectors':str(V),'nonzero_rank_one_determinants':list(map(str,rank_one))})
# Check both actual quadratic relations,not just eigenvalues.
R=s.zeros(16,6)
for j,(a,b)in enumerate(pairs):
 R[4*a+b,j]=R[4*b+a,j]=s.Rational(1,2)
 for k,(a,b)in enumerate(pairs):R[4*a+b,j]+=Th[k,j];R[4*b+a,j]-=Th[k,j]
planes=[]
for eps in[1,-1]:
 X=s.Matrix([1,u*(1+eps*s.I),0,0]);Y=s.Matrix([0,0,(1-eps*s.I)/(2*u),1]);rel=s.kronecker_product(X,Y)-s.I*s.kronecker_product(Y,X);sym=s.Matrix([rel[4*a+b]+rel[4*b+a]for a,b in pairs]);assert all(zero(q)for q in R*sym-rel)
 assert all(isunit(q)for q in[X[0],X[1],Y[2],Y[3]]);planes.append({'X':list(map(str,X)),'Y':list(map(str,Y))})
ore=[]
for missing in range(4):
 inside=[k for k,(a,b)in enumerate(pairs)if missing not in[a,b]];outside=[k for k in range(6)if k not in inside];candidates=[(a,b,Th[a,b])for a in outside for b in inside if isunit(Th[a,b])];assert candidates
 a,b,value=candidates[0];ore.append({'missing_axis':missing,'row':a,'column':b,'nonzero_block_entry':str(value)})
report={'status':'PASS','scope':'All nonzero parameters u with(1+4u^4)(1+8u^4)nonzero.','quantum_plane_relation_planes':planes,'quantum_parameter':'i,for X*Y=i*Y*X;opposite order inverts it.','partition_certificates':reports,'ore_obstruction_blocks':ore,'limitations':['These are quadratic relation planes;injectivity of a quantum-plane subalgebra is not asserted.','No degree-one graded Ore presentation over a three-generator quadratic AS3 base,or graded double-Ore presentation over a two-generator AS2 base,is possible.','AS regularity of these candidates remains unproved;the obstruction concerns these specific constructions.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_ten_weight_quantum_planes_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: all7 support partitions,exactly two quantum-plane relation planes,and all degree-one Ore/double-Ore obstructions')
