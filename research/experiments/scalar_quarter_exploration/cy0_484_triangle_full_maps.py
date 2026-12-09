import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
x=s.Symbol('x');F=s.QQ.alg_field_from_poly(s.Poly(x**12-x**6+1,x),alias='xi');xi=F.unit;one=F.one;ii=xi**9;r=xi**4;om=r**6
assert ii*ii==-one and r**6+r**3+one==F.zero
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());N=[[s.Rational(v)for v in row]for row in D['N']];pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];ij=[(j,k)for j in range(12)for k in range(j+1,12)]

def candidate(exponent,sign):
 r=xi**(4*exponent);om=r**6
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
 assert DomainMatrix(C,(12,12),F).rank()==6
 return C,R

def known(theta):
 ff=[F.zero]*27;terms={(0,1,0):F.one,(1,0,1):F.one,(2,1,0):F.one,(1,2,1):F.one,(2,1,2):F.one,(0,2,1):theta,(2,0,2):theta,(0,2,0):theta**2,(1,0,2):theta**2}
 for ww,c in terms.items():ff[9*ww[0]+3*ww[1]+ww[2]]=c
 nu=DomainMatrix([[F.zero,F.zero,theta],[F.one,F.zero,F.zero],[F.zero,F.one,F.zero]],(3,3),F);return ff,nu.inv().scalarmul(ii)
from itertools import permutations,product
T=[0,2,3];pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];Z=[[F.zero]*12 for _ in range(16)]
for j,(a,b)in enumerate(pairs):Z[4*a+b][j]=Z[4*b+a][j]=F.convert(s.Rational(1,2));Z[4*a+b][j+6]=ii;Z[4*b+a][j+6]=-ii
records=[]
for exponent in[1,2,4,5,7,8]:
 for sign in[1,-1]:
  C,R=candidate(exponent,sign)
  def w4(a,b,c,d):return sum((Z[4*a+b][j]*C[j][k]*Z[4*c+d][k]for j in range(12)for k in range(12)if Z[4*a+b][j]!=F.zero and Z[4*c+d][k]!=F.zero),F.zero)
  fc=[w4(1,T[a],T[b],T[c])for a,b,c in product(range(3),repeat=3)];cross=[0,3,4];L=DomainMatrix([[R[4*1+a][j]for j in cross]for a in T],(3,3),F);NN=DomainMatrix([[R[4*a+1][j]for j in cross]for a in T],(3,3),F);sc=(NN*L.inv()).scalarmul(-F.one)
  found=[]
  for label,theta in[('T14',(xi**4)**6),('T15',(xi**4)**12)]:
   fs,sig=known(theta)
   for perm in permutations(range(3)):
    ff=[F.zero]*27
    for ww in product(range(3),repeat=3):nn=tuple(perm[a]for a in ww);ff[9*nn[0]+3*nn[1]+nn[2]]=fs[9*ww[0]+3*ww[1]+ww[2]]
    if any((a==F.zero)!=(b==F.zero)for a,b in zip(ff,fc)):continue
    j=next(9*a+3*b+c for a,b,c in permutations(range(3))if ff[9*a+3*b+c]!=F.zero);cc=ff[j]/fc[j];aa=cc*fc[3]/ff[3];bb=cc*fc[10]/ff[10];ds=[aa,bb,F.one];scale=aa*bb*cc
    if not all(ff[9*a+3*b+c]*ds[a]*ds[b]*ds[c]==scale*fc[9*a+3*b+c]for a,b,c in product(range(3),repeat=3)):continue
    P=[[F.zero]*3 for _ in range(3)]
    for a in range(3):P[perm[a]][a]=ds[perm[a]]
    PD=DomainMatrix(P,(3,3),F);assert sc*PD==PD*sig
    # Check the full 6-dimensional relation space,not just the cubic map.
    RB=[[F.zero]*6 for _ in range(16)]
    for a,b in product(range(3),repeat=2):
     for j in range(3):RB[4*T[a]+T[b]][j]=fs[9*j+3*a+b]
    st=sig.to_list()
    for j in range(3):
     RB[4*1+T[j]][3+j]=F.one
     for a in range(3):RB[4*T[a]+1][3+j]=-st[a][j]
    P4=[[F.zero]*4 for _ in range(4)];P4[1][1]=F.one
    for a,b in product(range(3),repeat=2):P4[T[a]][T[b]]=P[a][b]
    PP=[[P4[a][c]*P4[b][d]for c,d in product(range(4),repeat=2)]for a,b in product(range(4),repeat=2)];RM=(DomainMatrix(PP,(16,16),F)*DomainMatrix(RB,(16,6),F)).to_list();SP=DomainMatrix([[RM[4*a+b][j]+RM[4*b+a][j]for j in range(6)]for a,b in pairs],(6,6),F)
    assert SP.det()!=F.zero and DomainMatrix(R,(16,6),F)*SP==DomainMatrix(RM,(16,6),F)
    found.append({'label':label,'permutation':perm})
  assert found;print('CANDIDATE',exponent,sign,'MAPS',found,flush=True);records.append({'exponent':exponent,'sign':sign,'maps':found})
Path('work/481_triangle_candidate_maps.json').write_text(json.dumps(records,indent=2)+'\n')
