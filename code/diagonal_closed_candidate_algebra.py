"""Original Gaussian relation frame, cyclic C and quartic tensor at a closed candidate."""
import functools,itertools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_number_field import CTX,tt,ii,Z,O
def original_algebra(rec,K,W,source,family):
 n=fmpq(rec['n']);vals=[K.h.context().constant(n)]+W+[O]
 @functools.cache
 def mono(ex):
  v=O
  for a,e in zip(vals,ex):
   for j in range(e):v=K.mul(v,a)
  return v
 def evaluate(p):return sum((c*mono(ex) for ex,c in p.to_dict().items()),Z)
 V=[evaluate(p) for p in source['V']];pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[Z]*12 for _ in range(12)]
 for row,(i,j) in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((fmpq_mpoly(c,pc)(n,n,0)*V[k] for k,c in enumerate(row) if c!='0'),Z);C[j][i]=-C[i][j]
 half=fmpq(1,2);LL=[[Z]*12 for _ in range(16)]
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-1)],[(11,half),(14,half)],[(15,1),(2,-half),(8,-half)],[(5,1),(10,1),(0,n),(2,n/2),(8,n/2)]]):
  for row,c in terms:LL[row][col]=CTX.constant(c)
 for col,(i,j) in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
 RR=[[sum((K.mul(LL[i][j],C[j][ell]) for j in range(12)),Z) for ell in range(6)] for i in range(16)]
 FC=[[sum((K.mul(LL[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)]
 tensor=[sum((K.mul(FC[i][k],LL[j][k]) for k in range(12)),Z) for i in range(16) for j in range(16)]
 assert all(tensor[64*b+16*c+4*d+a]==K.mul(ii,tensor[64*a+16*b+4*c+d]) for a,b,c,d in itertools.product(range(4),repeat=4))
 return C,LL,RR,tensor
