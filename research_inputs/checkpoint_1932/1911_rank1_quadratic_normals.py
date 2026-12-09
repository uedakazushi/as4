exec(open('work/1908_rank1_quadratic_center.py').read().split('blocks=[]')[0])
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
blocks=[]
for j in range(4):
 BB=s.zeros(64,16);LL=s.zeros(64,16)
 for u in range(16):BB[4*u+j,u]=1;LL[16*j+u,u]=1
 blocks.append((N*BB,N*LL))
allnorm=[]
for signs in product([1,-1,s.I,-s.I],repeat=4):
 ZZ=s.Matrix.vstack(*[right-sign*left for (right,left),sign in zip(blocks,signs)]);DD=DomainMatrix.from_Matrix(ZZ.applyfunc(s.expand)).convert_to(s.QQ_I);KK=DD.nullspace().to_Matrix().T
 if KK.cols<=6:continue
 row=s.Matrix.hstack(R,KK);_,piv=row.rref();rep=[row[:,col] for col in piv if col>=6];print('NORMALS',signs,'dim',len(rep),[[(str(Y[j])+str(Y[k]),str(co[4*j+k])) for j,k in product(range(4),repeat=2) if co[4*j+k]!=0] for co in rep],flush=True)
 allnorm.append({'signs':list(map(str,signs)),'representatives':[[str(x) for x in co] for co in rep]})
Path('work/1911_rank1_quadratic_normals.json').write_text(json.dumps(allnorm,indent=2)+'\n')
