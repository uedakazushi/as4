import json,sympy as s
from pathlib import Path
from itertools import combinations,product
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);weights=D['weights'];ii=s.I;z=[0]*18
for j in[3,6,7,17]:z[j]=1
for j,v in{14:1,15:2,12:2,2:-4,1:4,9:s.Rational(-1,2),0:s.Rational(9,2),11:2,5:2}.items():z[j]=v
Z=s.zeros(16,12)
for j,(a,b)in enumerate(combinations(range(4),2)):Z[4*a+b,j]=Z[4*b+a,j]=s.Rational(1,2);Z[4*a+b,j+6]=ii;Z[4*b+a,j+6]=-ii
for low in combinations(range(4),2):
 grad=[0 if j in low else 1 for j in range(4)];mind=min(sum(a*b for a,b in zip(w,grad))for j,w in enumerate(weights)if z[j]!=0);zz=[z[j]if sum(a*b for a,b in zip(w,grad))==mind else 0 for j,w in enumerate(weights)];C=s.zeros(12)
 for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(zz)):C[a,b]=v;C[b,a]=-v
 W=Z*C*Z.T;cols=W.rref()[1];R=W[:,cols];sr=s.Matrix([[R[4*a+b,k]+R[4*b+a,k]for k in range(len(cols))]for a,b in combinations(range(4),2)]).rank();print('LOW',low,'SUPPORT',[j for j,v in enumerate(zz)if v],'RANK',len(cols),'SYM',sr,flush=True)
 if len(cols)!=6:continue
 M=s.zeros(64,48)
 for j,k in product(range(6),range(4)):
  for a,b in product(range(4),repeat=2):M[16*k+4*a+b,4*j+k]+=R[4*a+b,j];M[16*a+4*b+k,24+4*j+k]+=R[4*a+b,j]
 rank=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rank();print('H3',64-rank,flush=True)
