exec(open('work/cy0_361_Kz_branch.py').read().split('for j in range(11):')[0])
from sympy.polys.matrices import DomainMatrix
from itertools import permutations
FF=F.subs({p:1,q:0,h:0});S=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,s.Rational(1,2),s.Rational(1,2)],[0,0,s.Rational(1,2),-s.Rational(1,2)]]);RR=s.kronecker_product(S,S)*FF;dom=s.QQ_I;red,pivs=DomainMatrix.from_Matrix(RR.T).convert_to(dom).rref();R6=red.to_Matrix()[:6,:];names=['a','b','e','f']
print('RELATIONS_ABEF')
for row in R6.tolist():print([(names[j//4]+names[j%4],str(s.factor(co)))for j,co in enumerate(row)if co])
# Seek a triangular 6-rule quadratic system for some order of these four generators.
for perm in permutations(range(4)):
 inv={j:i for i,j in enumerate(perm)};descending=[4*j+k for j in range(4)for k in range(4)if inv[j]>inv[k]]
 M=R6[:,descending]
 if M.det()!=0:
  rules=M.inv()*R6; bad=False
  for row,lead in zip(rules.tolist(),descending):
   for j,co in enumerate(row):
    if co and j!=lead and (inv[j//4],inv[j%4])>=(inv[lead//4],inv[lead%4]):bad=True
  if not bad:print('TRIANGULAR_ORDER',''.join(names[j]for j in perm))
json.dump({'canonical_relations_abef':[[str(co)for co in row]for row in R6.tolist()]},open('work/361_Kz_canonical.json','w'),indent=2)
