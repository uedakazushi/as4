import sys,sympy as s,json
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
from sympy.polys.matrices import DomainMatrix
a,b,c,d=Y;U=[a*a,a*c,a*d,b*d,c*c];Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];ai=list(combinations(range(1,5),2));z=s.symbols('A0:6');lam=s.symbols('l0:5');eta=s.symbols('e0:15');A=s.zeros(5)
for val,(j,k)in zip(z,ai):A[j,k]=val;A[k,j]=-val
O=[]
for j in range(5):
 B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
 for r in range(2):
  for col in range(2,4):T[r,col]=B[r,col];T[col,r]=-B[r,col]
 T[2,3]=lam[j];T[3,2]=-lam[j];O.append(T)
q=list(map(tensor_quad,U));ov=[s.Matrix(list(T))for T in O];w0=s.zeros(256,1)
def wedge(v,w):return s.kronecker_product(v,w)-s.kronecker_product(w,v)
for j,k in ai:w0+=A[j,k]*wedge(q[j],q[k])
for j in range(5):w0+=wedge(q[j],ov[j])
for val,(j,k)in zip(eta,combinations(range(6),2)):w0+=val*wedge(K[j],K[k])
var=list(z)+list(lam)+list(eta);full=cyclic(w0,s.I);rows=[j for j,word in enumerate(WORDS)if sum(ch>=2 for ch in word)<=2];M=full[rows,:].jacobian(var).applyfunc(s.expand);N=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).nullspace().to_Matrix();print('FILTERED_CORE',M.shape,'KERNEL',N.rows,flush=True);assert(M*N.T).applyfunc(s.expand)==s.zeros(M.rows,N.rows)
co=s.symbols('z0:'+str(N.rows));sol=N.T*s.Matrix(co);sub=dict(zip(var,sol));pf=A[1,2]*A[3,4]-A[1,3]*A[2,4]+A[1,4]*A[2,3];H=s.factor((pf*lam[0]).subs(sub,simultaneous=True));print('H',H,flush=True)
Path('work/402_omitbc_filtered_core.json').write_text(json.dumps({'variables':list(map(str,var)),'rows':rows,'M':[[str(v)for v in row]for row in M.tolist()],'N':[[str(v)for v in row]for row in N.tolist()],'H':str(H)},indent=2)+'\n')
C=s.zeros(11)
for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-C[j,k]
for j in range(5):
 for idx,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+idx]=O[j][rr,cc];C[5+idx,j]=-O[j][rr,cc]
for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
C=C.subs(sub,simultaneous=True).applyfunc(s.expand);AA=C[1:5,1:5];pa=s.factor(AA[0,1]*AA[2,3]-AA[0,2]*AA[1,3]+AA[0,3]*AA[1,2]);adj=s.Matrix([[0,-AA[2,3],AA[1,3],-AA[1,2]],[AA[2,3],0,-AA[0,3],AA[0,2]],[-AA[1,3],AA[0,3],0,-AA[0,1]],[AA[1,2],-AA[0,2],AA[0,1],0]]);BB=C[1:5,5:11];EE=(pa*C[5:11,5:11]+BB.T*adj*BB).applyfunc(s.expand);polys=[s.factor(EE[j,k])for j,k in combinations(range(5),2)];print('SCHUR',list(map(str,polys)),flush=True)
Path('work/402_omitbc_filtered_schur.json').write_text(json.dumps({'C':[[str(v)for v in row]for row in C.tolist()],'pf':str(pa),'E':list(map(str,polys))},indent=2)+'\n')
