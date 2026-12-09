import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
a,b,c,d=Y;av=s.symbols('A0:6');mu=s.Symbol('mu');lv=s.symbols('l0:12');eta=s.symbols('e0:15');var=list(av)+[mu]+list(lv)+list(eta);ij=list(combinations(range(1,5),2));rows=[j for j,word in enumerate(WORDS)if sum(ch!=0 for ch in word)<=2]
models={'g3':[a*a,a*b,a*c,a*d,b*b],'g2in':[a*a,a*b,a*c,b*b,c*c],'g2out':[a*a,a*b,a*d,b*b,c*c],'g1in':[a*a,a*b,b*b,b*c,c*c],'g1out':[a*a,a*d,b*b,b*c,c*c],'g0':[a*a,b*b,b*c,c*c,d*d]}
def wedge(v,w):return s.kronecker_product(v,w)-s.kronecker_product(w,v)
records=[]
for name,U in models.items():
 Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5)
 for val,(j,k)in zip(av,ij):A[j,k]=val;A[k,j]=-val
 O=[]
 for j in range(5):
  B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
  for cc in range(1,4):T[0,cc]=B[0,cc];T[cc,0]=-B[0,cc]
  for n,(rr,cc)in enumerate(combinations(range(1,4),2)):
   val=mu if j==0 and n==0 else 0 if j==0 else lv[3*(j-1)+n];T[rr,cc]=val;T[cc,rr]=-val
  O.append(T)
 qt=list(map(tensor_quad,U));w0=s.zeros(256,1)
 for j,k in ij:w0+=A[j,k]*wedge(qt[j],qt[k])
 for j in range(5):w0+=wedge(qt[j],s.Matrix(list(O[j])))
 for val,(j,k)in zip(eta,combinations(range(6),2)):w0+=val*wedge(K[j],K[k])
 M=cyclic(w0,s.I)[rows,:].jacobian(var).applyfunc(s.expand);N=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).nullspace().to_Matrix();assert(M*N.T).applyfunc(s.expand)==s.zeros(M.rows,N.rows);print('MODEL',name,M.shape,N.rows,flush=True)
 C=s.zeros(11)
 for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-C[j,k]
 for j in range(5):
  for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
 for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
 co=s.symbols('z0:'+str(N.rows));C=C.subs(dict(zip(var,N.T*s.Matrix(co))),simultaneous=True).applyfunc(s.expand);AA=C[1:5,1:5];pf=s.expand(AA[0,1]*AA[2,3]-AA[0,2]*AA[1,3]+AA[0,3]*AA[1,2]);adj=s.Matrix([[0,-AA[2,3],AA[1,3],-AA[1,2]],[AA[2,3],0,-AA[0,3],AA[0,2]],[-AA[1,3],AA[0,3],0,-AA[0,1]],[AA[1,2],-AA[0,2],AA[0,1],0]]);BB=C[1:5,5:11];E=(pf*C[5:11,5:11]+BB.T*adj*BB).applyfunc(s.expand);H=s.expand(pf*C[0,8]);test=s.expand(2*s.I*E[0,1]-H);print('H',s.factor(H),'IDENTITY',test==0,flush=True);cols=list(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1]);rr=list(DomainMatrix.from_Matrix(M[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(34)if j not in cols];NN=(N[:,free].inv(method='DM')*N).applyfunc(s.expand);records.append({'name':name,'N':[[str(v)for v in row]for row in NN.tolist()],'free':free,'constraint_rows':rr,'constraint_cols':cols,'constraint_det':str(s.expand(M[rr,cols].det()))})
Path('research_inputs/scalar_quarter_three_syzygy_support_point_witness.json').write_text(json.dumps({'families':records},indent=2)+'\n')
