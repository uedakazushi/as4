import json
from pathlib import Path
from itertools import combinations
from flint import nmod_mat
import sympy as s
p=1009;ii=469;D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);zz=[0]*18
for j in[3,6,7,17]:zz[j]=1
for j,v in{14:1,15:2,12:2,2:-4,1:4,9:s.Rational(-1,2),0:s.Rational(9,2),11:2,5:2}.items():zz[j]=v
CC=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(zz)):CC[a,b]=v;CC[b,a]=-v
Z=s.zeros(16,12)
for j,(a,b)in enumerate(combinations(range(4),2)):Z[4*a+b,j]=Z[4*b+a,j]=s.Rational(1,2);Z[4*a+b,j+6]=ii;Z[4*b+a,j+6]=-ii
WW=list(Z*CC*Z.T)
def mod(q):num,den=s.cancel(q).as_numer_denom();return int(num)%p*pow(int(den)%p,-1,p)%p
w=list(map(mod,WW));dims=[1,4,6,4,1]
def mat(rows,ncols=None):return nmod_mat(rows,p)if rows else nmod_mat(0,ncols,p)
def rref(M):
 R,rank=M.rref();piv=[next(k for k in range(M.ncols())if R[j,k])for j in range(rank)];return R,piv

def rb(M):
 R,piv=rref(M);return mat([[int(R[j,k])for k in range(M.ncols())]for j in range(len(piv))],M.ncols())
def null(M):
 R,piv=rref(M);free=[k for k in range(M.ncols())if k not in piv];out=[[0]*len(free)for k in range(M.ncols())]
 for j,k in enumerate(free):
  out[k][j]=1
  for ell,c in enumerate(piv):out[c][j]=-int(R[ell,k])%p
 return mat(out,len(free))
def extract(M,rs,cs):return mat([[int(M[r,c])for c in cs]for r in rs],len(cs))
coordinates={0:mat([[1]])};words={0:[0]}
for n in range(1,5):
 F=mat([w[j*4**(4-n):(j+1)*4**(4-n)]for j in range(4**n)]);_,rs=rref(F.transpose());B=extract(F,rs,list(range(F.ncols())));_,cs=rref(B);coord=extract(F,list(range(F.nrows())),cs)*extract(B,list(range(B.nrows())),cs).inv();coordinates[n]=coord;words[n]=rs;assert coord.ncols()==dims[n]
axis=[tuple(int(k==j)for k in range(4))for j in range(4)]
def key(U):return tuple(tuple(int(U[j,k])for k in range(4))for j in range(U.nrows()))
def ideal(U):
 out={0:mat([],1)}
 for n in range(1,5):
  rows=[[sum(int(U[j,k])*int(coordinates[n][4*ww+k,c])for k in range(4))%p for c in range(dims[n])]for ww in words[n-1]for j in range(U.nrows())];out[n]=rb(mat(rows,dims[n]))
 return out
ideals={}
def getideal(U):
 k=key(U)
 if k not in ideals:ideals[k]=ideal(U)
 return ideals[k]
def colon(J,x):
 JJ=getideal(J);colon={}
 for n in range(4):
  mul=mat([[sum(x[k]*int(coordinates[n+1][4*ww+k,c])for k in range(4))%p for c in range(dims[n+1])]for ww in words[n]]);eq=mul*null(JJ[n+1]);colon[n]=rb(null(eq.transpose()).transpose())
 U=colon[1];generated=getideal(U);good=True
 for n in range(4):
  if key_n(colon[n])!=key_n(generated[n]):good=False
 return U,good

def key_n(U):return tuple(tuple(int(U[j,k])for k in range(U.ncols()))for j in range(U.nrows()))
if __name__=='__main__':
 for mask in range(1,16):
  U=rb(mat([axis[k]for k in range(4)if mask>>k&1]))
  for j in range(4):
   if not mask>>j&1:continue
   J=rb(mat([axis[k]for k in range(4)if mask>>k&1 and k!=j],4));C,good=colon(J,axis[j]);print('COLON',mask,'remove',j,'target',key(C),'LINEAR',good,flush=True)
