"""Primitive changes including linear Gaussian residue factors.
The quotient generator is reduced before its coordinate vector is formed.
Parent arithmetic and all pinned higher-degree helpers remain unchanged.
"""
from exact_gaussian_number_field import Field,fmpq_mat,fmpq,CTX,tt,ii,Z,O

def simplify(rec,fac):
 K=Field(fac['coefficients']);W=[K.eval(p,tt) for p in rec['W_coordinates']];best=None
 for label,u in [('W4',W[4]),('W3',W[3]),('W0',W[0]),('W3+W4',W[3]+W[4]),('T',K.norm(tt))]:
  powers=[O]
  for j in range(1,K.m+1):powers.append(K.mul(powers[-1],u))
  A=fmpq_mat([K.vec(K.mul(p,phase)) for phase in [O,ii] for p in powers[:-1]]).transpose()
  if A.rank()!=K.d:continue
  B=fmpq_mat([K.vec(p) for p in [powers[-1]]+W+[K.norm(tt)]]).transpose();X=A.solve(B,algorithm='dixon');assert A*X==B
  coeff=[[-X[k,0],-X[k+K.m,0]] for k in range(K.m)]+[[fmpq(1),fmpq(0)]]
  bit=sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for row in coeff for c in row)+sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for c in X.entries())
  if best is None or bit<best[0]:best=(bit,label,coeff,X)
 bit,label,coeff,X=best;F=Field(coeff);newW=[F.poly([X[k,j] for k in range(F.d)]) for j in range(1,9)]
 return F,newW,{'primitive':label,'coefficient_complexity':bit,'polynomial':[[str(c) for c in row]for row in coeff],'W_coordinates':[[str(c) for c in F.vec(w)]for w in newW]}
