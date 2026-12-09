import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
a,b,c,d=Y;mon=[a*a,a*c,a*d,c*c,c*d,d*d];gv=s.symbols('g0:12');lv=s.symbols('l0:12');eta=s.symbols('e0:15');var=list(gv)+list(lv)+list(eta);rows=[j for j,word in enumerate(WORDS)if sum(ch!=1 for ch in word)<=3]
G1=sum(v*m for v,m in zip(gv[:6],mon));G2=sum(v*m for v,m in zip(gv[6:],mon));U=[b*a,b*c,b*d,G1,G2];Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5);A[1,3]=A[2,4]=1;A[3,1]=A[4,2]=-1
models={'normal':s.Matrix([[0,0,0,0],[0,0,0,0],[0,0,0,1],[0,0,-1,0]]),'contains':s.zeros(4),'general':s.zeros(4)};models['contains'][0,2]=1;models['contains'][2,0]=-1;models['general'][0,3]=models['general'][2,3]=1;models['general'][3,0]=models['general'][3,2]=-1

def wedge(v,w):return s.kronecker_product(v,w)-s.kronecker_product(w,v)
records=[]
for name,O0 in models.items():
 O=[O0]
 for j in range(1,5):
  B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
  for cc in [0,2,3]:T[1,cc]=B[1,cc];T[cc,1]=-B[1,cc]
  for ix,(rr,cc)in enumerate(combinations([0,2,3],2)):T[rr,cc]=lv[3*(j-1)+ix];T[cc,rr]=-lv[3*(j-1)+ix]
  O.append(T)
 qt=list(map(tensor_quad,U));w0=s.zeros(256,1)
 for j,k in combinations(range(5),2):w0+=A[j,k]*wedge(qt[j],qt[k])
 for j in range(5):w0+=wedge(qt[j],s.Matrix(list(O[j])))
 for val,(j,k)in zip(eta,combinations(range(6),2)):w0+=val*wedge(K[j],K[k])
 f=cyclic(w0,s.I)[rows,:].applyfunc(s.expand);M=f.jacobian(var).applyfunc(s.expand);assert not set.union(set(),*(v.free_symbols for v in M));const=f.subs(dict.fromkeys(var,0));aug=M.row_join(-const);rref,piv=DomainMatrix.from_Matrix(aug).convert_to(s.QQ_I).rref();rr=rref.to_Matrix();print('MODEL',name,'RANK',len(piv),'CONSISTENT',39 not in piv,flush=True)
 if 39 in piv:continue
 part=s.zeros(39,1)
 for j,col in enumerate(piv):part[col]=rr[j,39]
 N=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).nullspace().to_Matrix();assert(M*part+const).applyfunc(s.expand)==s.zeros(M.rows,1);assert(M*N.T).applyfunc(s.expand)==s.zeros(M.rows,N.rows);co=s.symbols('z0:'+str(N.rows));sub=dict(zip(var,part+N.T*s.Matrix(co)));C=s.zeros(11)
 for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-A[j,k]
 for j in range(5):
  for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
 for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
 C=C.subs(sub,simultaneous=True).applyfunc(s.expand);AA=C[1:5,1:5];BB=C[1:5,5:11];E=(C[5:11,5:11]+BB.T*AA.inv()*BB).applyfunc(s.expand);omega=C[0,5:11];S=s.Matrix.hstack(*omega.nullspace());EE=(S.T*E*S).applyfunc(s.expand);polys=[s.factor(EE[j,k])for j,k in combinations(range(5),2)if EE[j,k]!=0];g1=s.expand(G1.subs(sub,simultaneous=True));g2=s.expand(G2.subs(sub,simultaneous=True));print('KERNEL',N.rows,'G1',g1,'G2',g2,flush=True);print('SCHUR',list(map(str,polys)),flush=True);records.append({'name':name,'part':list(map(str,part)),'N':[[str(v)for v in row]for row in N.tolist()],'G1':str(g1),'G2':str(g2),'Schur':list(map(str,polys))})
Path('work/406_reduced_low_core.json').write_text(json.dumps({'families':records},indent=2)+'\n')
