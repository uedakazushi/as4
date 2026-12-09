import sympy as s,json,sys
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
from sympy.polys.matrices import DomainMatrix
ij=list(combinations(range(11),2));phase=[s.Integer(1)]*5+[-s.I]*6;D=s.diag(*[phase[j]*phase[k]for j,k in ij]);pars=s.symbols('k p0 q0 r0');dom=s.QQ_I.poly_ring(*pars)
for name in ['A','B','C','D','E','F','G','H','I','J','K']:
 rec=json.load(open('work/371_D1_dir_'+name+'_full.json'));N=s.Matrix(rec['N'])*D;n=N.rows;free=[j for j in range(55)if j not in rec['real_constraint_cols']];assert len(free)==n;N=(N[:,free].inv()*N).applyfunc(s.cancel);assert N[:,free]==s.eye(n);den=[]
 for j in range(n):
  den.append(s.factor(s.lcm_list([s.denom(v)for v in N.row(j)])));N[j,:]=(den[-1]*N.row(j)).applyfunc(s.cancel)
 assert all(not s.denom(v).free_symbols for v in N);raw=(N*D.inv()).applyfunc(s.expand);det=dom.to_sympy(DomainMatrix.from_Matrix(raw[:,free]).convert_to(dom).det());rminor=s.sympify(rec['real_constraint_determinant']);fac=s.factor_list(det,*pars,extension=s.I)[1] if len(pars)==1 else []
 for dd in den:
  for f,e in s.factor_list(dd,*pars)[1]:assert s.rem(s.Poly(rminor,*pars,extension=s.I),s.Poly(f,*pars,extension=s.I)).is_zero
 Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert(M*raw.T).applyfunc(s.expand)==s.zeros(256,n);rec.update(N=[[str(v)for v in row]for row in raw.tolist()],kernel_pivot=free,kernel_determinant=str(s.factor(det)));zz=s.symbols('z:'+str(n));A=s.zeros(11)
 for val,(j,l)in zip(raw.T*s.Matrix(zz),ij):A[j,l]=val;A[l,j]=-val
 P=s.diag(*phase);C=(P*A*P).applyfunc(s.expand)
 def pf4(ix):
  j,l,m,n=ix;return s.expand(C[j,l]*C[m,n]-C[j,m]*C[l,n]+C[j,n]*C[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+l]for j in range(5)))for l in range(6)];assert H==[0]*6;rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/371_D1_dir_'+name+'_normalized_full.json').write_text(json.dumps(rec,indent=2)+'\n');print('NORMALIZED_CHART_PASS',name,'newNminor',s.factor(det),flush=True)
