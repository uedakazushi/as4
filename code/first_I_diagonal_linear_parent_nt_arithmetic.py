"""Bounded exact QQ(n,t)[xi]/(xi^2-t^2+4) with base units only.
The n-1 factor is deliberately NOT a unit.
"""
from flint import fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

class NTArithmetic(Arithmetic):
 def __init__(self):
  super().__init__();self.C=fmpq_mpoly_ctx.get(('n','t'));self.h,self.u=self.C.gens();n,t=self.h,self.u;self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.units=[n,n+1,n-3,t,t-2,t+2];self.delta=self.poly(t*t-4);self.P0=(self.Z,self.Z);self.P1=(self.O,self.Z)
 def padd(self,A,B):return(self.add(A[0],B[0]),self.add(A[1],B[1]))
 def pneg(self,A):return(self.neg(A[0]),self.neg(A[1]))
 def psub(self,A,B):return self.padd(A,self.pneg(B))
 def pscale(self,A,c):return(self.mul(A[0],c),self.mul(A[1],c))
 def pmult(self,A,B):return(self.add(self.mul(A[0],B[0]),self.mul(self.delta,self.mul(A[1],B[1]))),self.add(self.mul(A[0],B[1]),self.mul(A[1],B[0])))
 def pnorm(self,A):return self.sub(self.mul(A[0],A[0]),self.mul(self.delta,self.mul(A[1],A[1])))
 def pinv(self,A):
  inv=self.inv(self.pnorm(A));return(self.mul(A[0],inv),self.neg(self.mul(A[1],inv)))
 def ptotal(self,values):
  out=self.P0
  for v in values:out=self.padd(out,v)
  return out
 def pencode(self,A):return list(map(self.encode,A))
 def pdecode(self,A):return tuple(map(self.decode,A))
 def punit(self,A):
  n,d=self.pnorm(A);self.unit(n);self.unit(d);return True

def unit_frame(a,matrix,unit_only=True):
 """Native Gauss with working-unit norms only; tracks positive row weights."""
 R=[list(row)for row in matrix];N=len(R);cols=len(R[0]);z,o=a.P0,a.P1;W=[[o if i==j else z for j in range(N)]for i in range(N)];piv=[];rank=0;normdet=a.O;cache={}
 while rank<min(N,cols):
  candidates=[]
  for i in range(rank,N):
   for j in range(cols):
    if j in piv or R[i][j]==z:continue
    key=str(R[i][j])
    if key not in cache:
     try:a.punit(R[i][j]);cache[key]=True
     except AssertionError:cache[key]=False
    if cache[key]or not unit_only:candidates.append(((sum(len(v.to_dict())for c in R[i][j]for v in c),j,i),i,j))
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];c=R[rank][j];normdet=a.mul(normdet,a.pnorm(c));iv=a.pinv(c);R[rank]=[a.pmult(v,iv)for v in R[rank]];W[rank]=[a.pmult(v,iv)for v in W[rank]]
  for i in range(N):
   if i==rank or R[i][j]==z:continue
   c=R[i][j];R[i]=[a.psub(v,a.pmult(c,w))for v,w in zip(R[i],R[rank])];W[i]=[a.psub(v,a.pmult(c,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('NT_XI_UNIT_FRAME',N,cols,'rank',rank,'column',j,'products',a.products,'degrees',a.maxdegrees,flush=True)
 return R,W,piv,normdet
