"""Shared exact affine systems for the normal decomposable-commutator configuration."""
from itertools import combinations
import sympy as s
from verify_scalar_large_commutators import K,cyclic,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y
MON=[a*a,a*c,a*d,c*c,c*d,d*d]
LOW=[j for j,w in enumerate(WORDS)if any(ch==1 for ch in w)]
HIGH=[j for j,w in enumerate(WORDS)if all(ch!=1 for ch in w)]
def coefficient_matrix(lv,eta):
 A=s.zeros(5);A[1,3]=A[2,4]=1;A[3,1]=A[4,2]=-1;O=[s.zeros(4)for _ in range(5)];O[0][2,3]=1;O[0][3,2]=-1
 O[3][1,2]=-s.I/2;O[3][2,1]=s.I/2;O[4][1,3]=-s.I/2;O[4][3,1]=s.I/2
 for j in range(1,5):
  for ix,(rr,cc)in enumerate(combinations([0,2,3],2)):O[j][rr,cc]=lv[3*(j-1)+ix];O[j][cc,rr]=-lv[3*(j-1)+ix]
 C=s.zeros(11)
 for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-A[j,k]
 for j in range(5):
  for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
 for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
 return C
def constraint(U,C):
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);w=s.zeros(256,1)
 for j,k in combinations(range(11),2):
  if C[j,k]!=0:w+=C[j,k]*(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]))
 return cyclic(w,s.I).applyfunc(s.expand)
def low_system():
 gv=s.symbols('g0:12');lv=s.symbols('l0:12');eta=s.symbols('e0:15');variables=list(gv)+list(lv)+list(eta);G1=sum(v*m for v,m in zip(gv[:6],MON));G2=sum(v*m for v,m in zip(gv[6:],MON));U=[b*a,b*c,b*d,G1,G2];C=coefficient_matrix(lv,eta);f=constraint(U,C)[LOW,:];M=f.jacobian(variables).applyfunc(s.expand);const=f.subs(dict.fromkeys(variables,0));return variables,U,C,M,const
