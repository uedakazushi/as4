import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
pairs=list(combinations(range(4),2));U=[Y[j]*Y[k]for j,k in pairs];Z=s.Matrix.hstack(*map(tensor_quad,U),*[s.I*v for v in K]);ij=list(combinations(range(12),2));columns=[s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j])for j,k in ij];M=s.Matrix.hstack(*[cyclic(v,s.I)for v in columns]);R=M.applyfunc(lambda v:s.expand((v+v.xreplace({s.I:-s.I}))/2));N=DomainMatrix.from_Matrix(R).convert_to(s.QQ).nullspace().to_Matrix();free=list(DomainMatrix.from_Matrix(N).convert_to(s.QQ).rref()[1]);N=(N[:,free].inv()*N).applyfunc(s.expand);assert N.shape==(18,66)and(M*N.T).applyfunc(s.expand)==s.zeros(256,18);z=s.symbols('z0:18');C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),ij):C[j,k]=val;C[k,j]=-val
weights=[]
for row in N.tolist():
 ww=set()
 for v,(j,k)in zip(row,ij):
  if v:
   ww.add(tuple(sum(q==v for q in pairs[j%6]+pairs[k%6])for v in range(4)))
 assert len(ww)==1;weights.append(ww.pop())
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([l for l in range(6)if l not in [j,k]]);adj[k,j]=-adj[j,k]
assert(C[:6,:6]*adj-p*s.eye(6)).applyfunc(s.expand)==s.zeros(6);B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand);print('VARIABLE_WEIGHTS',list(zip(map(str,z),weights)),flush=True);print('PF_TERMS',len(s.Poly(p,*z).terms()),flush=True)
for j,k in combinations(range(6),2):
 weight=tuple(sum(q==v for q in pairs[j]+pairs[k])for v in range(4))
 if len(set(pairs[j]+pairs[k]))==3:
  zz=z[weights.index(weight)];target=s.Poly(p*zz,*z);ee=s.Poly(E[j,k],*z);mon,lead=target.terms()[0];ratio=ee.coeff_monomial(mon)/lead;okay=s.expand(E[j,k]-ratio*p*zz)==0;print('SHARED',pairs[j],pairs[k],zz,'MULTIPLE',okay,'RATIO',ratio,flush=True)
repeat={zz:0 for zz,wt in zip(z,weights)if wt!=(1,1,1,1)};print('PURE_PF',s.factor(p.subs(repeat)),flush=True)
for j,k in combinations(range(6),2):
 if len(set(pairs[j]+pairs[k]))==4:print('PURE_SCHUR',pairs[j],pairs[k],s.factor(E[j,k].subs(repeat)),flush=True)
Path('work/415_c0_four_points_real.json').write_text(json.dumps({'N':[[str(v)for v in row]for row in N.tolist()],'free':free,'weights':weights,'C':[[str(v)for v in row]for row in C.tolist()],'pf':str(p),'E':{str((j,k)):str(E[j,k])for j,k in combinations(range(6),2)}},indent=2)+'\n')
