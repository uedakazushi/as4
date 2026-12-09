"""Original closed diagonal tensor with an algebraic coefficient n and all nine W coordinates."""
import functools,itertools
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_number_field import Field,CTX,tt,ii,Z,O

def simplify_parameterized_candidate(rec,fac):
 K=Field(fac['coefficients']);oldn=K.eval(rec['n_coordinate'],tt);oldW=[K.eval(p,tt) for p in rec['W_coordinates']]+[K.eval(rec['W8_coordinate'],tt)];best=None
 for label,u in [('W4',oldW[4]),('W3',oldW[3]),('W0',oldW[0]),('n+W3',oldn+oldW[3]),('n+W4',oldn+oldW[4]),('T',tt)]:
  powers=[O]
  for j in range(1,K.m+1):powers.append(K.mul(powers[-1],u))
  A=fmpq_mat([K.vec(K.mul(p,phase)) for phase in [O,ii] for p in powers[:-1]]).transpose()
  if A.rank()!=K.d:continue
  B=fmpq_mat([K.vec(p) for p in [powers[-1],oldn]+oldW+[tt]]).transpose();X=A.solve(B,algorithm='dixon');assert A*X==B;coeff=[[-X[k,0],-X[k+K.m,0]] for k in range(K.m)]+[[fmpq(1),fmpq(0)]];bits=sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for row in coeff for c in row)+sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for c in X.entries())
  if best is None or bits<best[0]:best=(bits,label,coeff,X)
 bits,label,coeff,X=best;F=Field(coeff);n=F.poly([X[k,1] for k in range(F.d)]);W=[F.poly([X[k,j] for k in range(F.d)]) for j in range(2,11)];oldT=F.poly([X[k,11] for k in range(F.d)])
 assert F.eval(rec['squarefree_polynomial'],oldT)==Z and F.eval(rec['n_coordinate'],oldT)==n
 for p,w in zip(rec['W_coordinates']+[rec['W8_coordinate']],W):assert F.eval(p,oldT)==w
 # Coefficient equation and projective affine-chart normalization are exact.
 assert F.eval(rec['coefficient_minimal_polynomial'],n)==Z and W[8]+rec['chart']*W[0]==O
 data={'primitive':label,'coefficient_complexity':bits,'polynomial':[[str(c) for c in row] for row in coeff],'n_coordinate':list(map(str,F.vec(n))),'W9_coordinates':[list(map(str,F.vec(w))) for w in W],'old_T':list(map(str,F.vec(oldT)))}
 return F,n,W,data

def original_parameterized_algebra(K,n,W,source,family):
 assert len(W)==9;values=[n]+W
 @functools.cache
 def monomial(ex):
  if not any(ex):return O
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return K.mul(values[j],monomial(tuple(pre)))
 V=[sum((c*monomial(ex) for ex,c in p.to_dict().items()),Z) for p in source['V']];pc=fmpq_mpoly_ctx.get(('x','y','t'))
 @functools.cache
 def npow(e):return O if e==0 else K.mul(n,npow(e-1))
 @functools.cache
 def coefficient(raw):return sum((c*npow(ex[0]+ex[1]) for ex,c in fmpq_mpoly(raw,pc).to_dict().items() if not ex[2]),Z)
 C=[[Z]*12 for _ in range(12)]
 for row,(i,j) in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((K.mul(coefficient(raw),V[k]) for k,raw in enumerate(row) if raw!='0'),Z);C[j][i]=-C[i][j]
 assert all(not sum((K.mul(coefficient(raw),v) for raw,v in zip(row,V)),Z) for row in family['linear_rows'])
 half=fmpq(1,2);LL=[[Z]*12 for _ in range(16)]
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-1)],[(11,half),(14,half)],[(15,1),(2,-half),(8,-half)],[(5,1),(10,1)]]):
  for row,c in terms:LL[row][col]=CTX.constant(c)
 LL[0][5]=n;LL[2][5]=n/2;LL[8][5]=n/2
 for col,(i,j) in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
 FC=[[sum((K.mul(LL[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)];R=[row[:6] for row in FC];w=[sum((K.mul(FC[i][k],LL[j][k]) for k in range(12)),Z) for i in range(16) for j in range(16)];assert all(w[64*b+16*c+4*d+a]==K.mul(ii,w[64*a+16*b+4*c+d]) for a,b,c,d in itertools.product(range(4),repeat=4))
 @functools.cache
 def pf(ix):
  if not ix:return O
  return sum(((-1 if j%2==0 else 1)*K.mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])) for j in range(1,len(ix))),Z)
 P=pf(tuple(range(6)));assert P and K.regular(P).det();assert all(not pf(tuple(range(6))+tail) for tail in itertools.combinations(range(6,12),2))
 return {'V':V,'C':C,'frame':LL,'R':R,'tensor':w,'P':P}
