import sympy as s,json,sys
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
r=json.load(open('work/369_D1_cd_A_full.json'));ij=list(combinations(range(11),2));phase=[s.Integer(1)]*5+[-s.I]*6;D=s.diag(*[phase[j]*phase[k]for j,k in ij]);N=s.Matrix(r['N'])*D;free=[j for j in range(55)if j not in r['real_constraint_cols']];F=N[:,free];N=(F.inv()*N).applyfunc(s.cancel);assert all(not s.denom(v).free_symbols for v in N);assert N[:,free]==s.eye(3);Nraw=N*D.inv();Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r['U']],*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert(M*Nraw.T).applyfunc(s.expand)==s.zeros(256,3);r['N']=[[str(v)for v in row]for row in Nraw.tolist()];r['kernel_pivot']=free;r['kernel_determinant']=str(s.factor(Nraw[:,free].det()));z=s.symbols('z:3');A=s.zeros(11)
for val,(j,k)in zip(Nraw.T*s.Matrix(z),ij):A[j,k]=val;A[k,j]=-val
P=s.diag(*phase);C=(P*A*P).applyfunc(s.expand)
def pf4(ix):
 j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];assert H==[0]*6;r.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/369_D1_cd_A_global_full.json').write_text(json.dumps(r,indent=2)+'\n');print('A_ALL_ALPHA_BETA_POLYNOMIAL_BASIS_PASS',r['kernel_determinant'],r['real_constraint_determinant'])
