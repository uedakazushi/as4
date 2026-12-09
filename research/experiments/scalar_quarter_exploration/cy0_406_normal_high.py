import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');sys.path.insert(0,'work')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
from gaussian_unit_kernel import gaussian_unit_kernel
from rect_minor import rect_minor,ordered_det
a,b,c,d=Y;rec=json.load(open('work/406_reduced_low_core.json'))['families'][0];co=s.symbols('z0:19');N=s.Matrix(rec['N']);part=s.Matrix(rec['part']);sol=part+N.T*s.Matrix(co);ch={co[11]:0,co[12]:-512-512*s.I,co[14]:512+512*s.I,co[15]:0};poly=s.sympify(rec['Schur'][0]).subs(ch,simultaneous=True);ch[co[10]]=s.solve(poly,co[10])[0];sol=[s.expand(v.subs(ch,simultaneous=True))for v in sol];G1=s.expand(s.sympify(rec['G1']).subs(ch,simultaneous=True));G2=s.expand(s.sympify(rec['G2']).subs(ch,simultaneous=True));print('BINARY_G',G1,G2,flush=True)
ff=s.symbols('f0:18');mon=[a*a,a*c,a*d,c*c,c*d,d*d];F=[sum(v*m for v,m in zip(ff[6*j:6*j+6],mon))for j in range(3)];U=[b*a+F[0],b*c+F[1],b*d+F[2],G1,G2];Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5);A[1,3]=A[2,4]=1;A[3,1]=A[4,2]=-1;O0=s.zeros(4);O0[2,3]=1;O0[3,2]=-1;O=[O0]
for j in range(1,5):
 B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
 for cc in [0,2,3]:T[1,cc]=B[1,cc];T[cc,1]=-B[1,cc]
 for ix,(rr,cc)in enumerate(combinations([0,2,3],2)):T[rr,cc]=sol[12+3*(j-1)+ix];T[cc,rr]=-sol[12+3*(j-1)+ix]
 O.append(T)
C=s.zeros(11)
for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-A[j,k]
for j in range(5):
 for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
for val,(j,k)in zip(sol[24:],combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
Z=s.Matrix.hstack(*map(tensor_quad,U),*K);w0=s.zeros(256,1)
for j,k in combinations(range(11),2):w0+=C[j,k]*(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]))
f=cyclic(w0,s.I).applyfunc(s.expand);rows=[j for j,word in enumerate(WORDS)if all(ch!=1 for ch in word)];low=[j for j in range(256)if j not in rows];assert f[low,:]==s.zeros(175,1);high=f[rows,:];M=high.jacobian(ff);const=high.subs(dict.fromkeys(ff,0));R=M.row_join(const).applyfunc(s.expand);pars=[v for v in co if v not in ch];print('HIGH_MATRIX',R.shape,'PARAMS',len(pars),flush=True);NN=gaussian_unit_kernel(R,pars);print('KERNEL',NN.rows,'F1a2',[s.factor(v)for v in NN[:,6]],'F2a2',[s.factor(v)for v in NN[:,12]],'CONSTANT',[s.factor(v)for v in NN[:,18]],flush=True)
Path('work/406_normal_high_raw.json').write_text(json.dumps({'R':[[str(v)for v in row]for row in R.tolist()],'N':[[str(v)for v in row]for row in NN.tolist()],'G1':str(G1),'G2':str(G2),'parameters':list(map(str,pars))},indent=2)+'\n')
