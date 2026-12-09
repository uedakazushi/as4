import sys,json,time
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;cases={'double3_lambda100':[b*b-d*d,b*c,a*c,a*d,b*d,c*d],'double3_lambda001':[b*b,b*c,a*c-d*d,a*d,b*d,c*d],'double3_lambda101':[b*b-d*d,b*c,a*c-d*d,a*d,b*d,c*d],'double3_lambda010':[b*b,b*c-d*d,a*c,a*d,b*d,c*d],'double3_lambda110':[b*b-d*d,b*c-d*d,a*c,a*d,b*d,c*d],'curv3_lambda100':[a*c-b*b-d*d,b*c,c*c,a*d,b*d,c*d],'curv3_lambda010':[a*c-b*b,b*c-d*d,c*c,a*d,b*d,c*d],'curv3_lambda001':[a*c-b*b,b*c,c*c-d*d,a*d,b*d,c*d]};reports=[]
for name,qs2 in cases.items():
 start=time.monotonic();qs=qs2;Z=s.Matrix.hstack(*list(map(tensor_quad,qs)),*[s.I*w for w in K]);pairs=list(combinations(range(12),2));W=s.Matrix.hstack(*[s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j])for j,k in pairs]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(66)]);R=M.applyfunc(s.re);DM=DomainMatrix.from_Matrix(R).convert_to(s.QQ);N=DM.nullspace().to_Matrix().T;free=N.T.rref()[1];N=N*N[list(free),:].inv();assert(M*N).applyfunc(s.expand)==s.zeros(256,N.cols);v=s.symbols('v:'+str(N.cols));C=s.zeros(12)
 for (j,k),co in zip(pairs,N*s.Matrix(v)):C[j,k]=co;C[k,j]=-co
 @lru_cache(None)
 def pf(ids):
  if not ids:return s.Integer(1)
  return s.expand(sum((-1)**(j+1)*C[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
 p=pf(tuple(range(6)));print(name,'DIM',N.cols,'PF',p,'SECONDS',round(time.monotonic()-start,2),flush=True);reports.append({'name':name,'quadrics':list(map(str,qs)),'kernel':[[str(co)for co in row]for row in N.tolist()],'pfaffian':str(p),'dimension':N.cols,'free_pairs':[pairs[j]for j in free]})
Path('work/931_finite_three_remaining_complement_kernels.json').write_text(json.dumps(reports,indent=2)+'\n')
