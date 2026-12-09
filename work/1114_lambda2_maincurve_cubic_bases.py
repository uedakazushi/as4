exec(open('work/1113_lambda2_maincurve_quadratic_center.py').read().split('for lam in')[0])
from itertools import combinations
for letters in combinations(range(3),2):
 external=tuple(j for j in range(4)if j not in letters);rows=[4*a+b for a,b in product(external,repeat=2)];rank=len(DomainMatrix.from_Matrix(R[rows,:]).convert_to(K).rref()[1]);inside=[16*a+4*b+c for a,b,c in product(letters,repeat=3)];outside=[j for j in range(64)if j not in inside];_,piv=DomainMatrix.from_Matrix(M[outside,:]).convert_to(K).rref();print('BASE',letters,'QUOTIENT_RANK',rank,'CUBIC_RELATION_DIM',44-len(piv),flush=True)
