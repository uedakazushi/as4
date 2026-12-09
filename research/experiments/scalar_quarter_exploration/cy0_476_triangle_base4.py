import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
x=s.Symbol('x');F=s.QQ.alg_field_from_poly(s.Poly(x**12-x**6+1,x),alias='xi');xi=F.unit;one=F.one;ii=xi**9;r=xi**4;om=r**6
assert ii*ii==-one and r**6+r**3+one==F.zero
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());N=[[s.Rational(v)for v in row]for row in D['N']];pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];ij=[(j,k)for j in range(12)for k in range(j+1,12)]
for sign in[1,-1]:
 q=(-om*r**2+F.convert(sign)*ii*(om**2-om)*r**8)/F.convert(4);t=-om*r**2-F.convert(2)*q;h=-r**2/(F.convert(3)*q)
 zz=[F.zero]*18
 for j in[0,12,16]:zz[j]=one
 zz[1]=om*r;zz[7]=om**2*r;zz[17]=r;zz[10]=q;zz[14]=om*q;zz[8]=t;zz[11]=om*t;zz[4]=zz[8]+zz[11];zz[5]=(-zz[8]-zz[10]+zz[11]+zz[14])/F.convert(3)
 C=[[F.zero for _ in range(12)]for _ in range(12)]
 for k,(a,b)in enumerate(ij):
  value=sum((F.convert(N[j][k])*zz[j]for j in range(18)),F.zero);C[a][b]=value;C[b][a]=-value
 CC=DomainMatrix(C,(12,12),F);Th=(CC.extract(list(range(6,12)),list(range(6)))*CC.extract(list(range(6)),list(range(6))).inv()).scalarmul(ii).to_list();R=[[F.zero]*6 for _ in range(16)]
 for j,(a,b)in enumerate(pairs):
  R[4*a+b][j]+=F.convert(s.Rational(1,2));R[4*b+a][j]+=F.convert(s.Rational(1,2))
  for k,(a,b)in enumerate(pairs):R[4*a+b][j]+=Th[k][j];R[4*b+a][j]-=Th[k][j]
 M=[[F.zero]*48 for _ in range(64)]
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for j in range(6):M[16*a+4*b+c][6*c+j]=R[4*a+b][j];M[16*a+4*b+c][24+6*a+j]=R[4*b+c][j]
 rank=DomainMatrix(M,(64,48),F).rank();print('SIGN',sign,'H3',64-rank,flush=True)

 T=[0,2,3];colsbase=[1,2,5];colscross=[0,3,4]
 L=DomainMatrix([[R[4*1+a][j]for j in colscross]for a in T],(3,3),F);RR=DomainMatrix([[R[4*a+1][j]for j in colscross]for a in T],(3,3),F)
 print('CROSS_RANKS',L.rank(),RR.rank(),flush=True)
 RB=[[R[4*a+b][j]for j in colsbase]for a in T for b in T];MB=[[F.zero]*18 for _ in range(27)]
 for a in range(3):
  for b in range(3):
   for c in range(3):
    for j in range(3):MB[9*a+3*b+c][3*c+j]=RB[3*a+b][j];MB[9*a+3*b+c][9+3*a+j]=RB[3*b+c][j]
 print('BASE_H3',27-DomainMatrix(MB,(27,18),F).rank(),flush=True)

 from itertools import product
 words=list(product(range(3),repeat=4));index={w:j for j,w in enumerate(words)};M4=[[F.zero]*81 for _ in range(81)];col=0
 for pos in range(3):
  for left in product(range(3),repeat=pos):
   for right in product(range(3),repeat=2-pos):
    for j in range(3):
     for a in range(3):
      for b in range(3):M4[index[left+(a,b)+right]][col]=RB[3*a+b][j]
     col+=1
 print('BASE_H4',81-DomainMatrix(M4,(81,81),F).rank(),flush=True)
