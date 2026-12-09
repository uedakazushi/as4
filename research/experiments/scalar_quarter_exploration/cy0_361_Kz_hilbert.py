exec(open('work/cy0_361_Kz_branch.py').read().split('for j in range(11):')[0])
from sympy.polys.matrices import DomainMatrix
I=s.eye(4);M=s.kronecker_product(F,I).row_join(s.kronecker_product(I,F));dom=s.QQ_I.frac_field(p,q,h);rank=len(DomainMatrix.from_Matrix(M).convert_to(dom).rref()[1]);print('GENERIC_A3',64-rank,'rank',rank,flush=True)
for pt in [(0,1,0),(1,0,0),(1,1,0),(1,1,1),(1,1,2)]:
 FF=F.subs(dict(zip([p,q,h],pt)));r2=DomainMatrix.from_Matrix(FF).convert_to(s.QQ_I).rref()[1];MM=s.kronecker_product(FF,I).row_join(s.kronecker_product(I,FF));rank=len(DomainMatrix.from_Matrix(MM).convert_to(s.QQ_I).rref()[1]);print(pt,'RANKR',len(r2),'A3',64-rank,flush=True)
