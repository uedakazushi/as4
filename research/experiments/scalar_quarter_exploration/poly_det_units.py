import sympy as s
from sympy.polys.matrices import DomainMatrix

def unit_det(B,pars,verbose=False):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();size=len(M);factor=dom.one;steps=0
 while size:
  rn=[sum(v!=dom.zero for v in row)for row in M];cn=[sum(M[i][j]!=dom.zero for i in range(size))for j in range(size)]
  candidates=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(size)for j in range(size)if M[i][j] and M[i][j].is_ground]
  if not candidates:break
  _,i,j=min(candidates)
  if i: M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);row0=M[0]
  M=[[M[i][j]-M[i][0]*inv*row0[j] if M[i][0] and row0[j] else M[i][j] for j in range(1,size)]for i in range(1,size)];size-=1;steps+=1
 if verbose:print('UNIT_PIVOTS',steps,'REMAINDER',size,flush=True)
 rem=dom.one if not size else DomainMatrix(M,(size,size),dom).det()
 return s.factor(dom.to_sympy(factor*rem))
