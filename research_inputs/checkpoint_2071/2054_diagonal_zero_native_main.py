import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import quotient
from apolar_native_quadratic_filtration import Matrix
u,A,B=s.symbols('u A B',real=True);tau=u+1;Delta=tau**3+tau*(A+B)-A*B;C0=A*(B+1)+B*(tau*tau+tau+1)+tau*tau
K=GaussianMultivariateFunctionField(u,A,B);DD=-K(C0)/K(Delta);val={0:K(A),1:K(B),2:K(tau),5:K.one,6:DD,10:K(B),11:K.one};rec=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));loc={'u':u};N=[[K(s.sympify(co,locals=loc)) for co in row] for row in rec['kernel']];C=[[K.zero for j in range(12)] for i in range(12)]
for row,(j,k) in zip(N,PAIRS):
 co=sum((co*val.get(n,K.zero) for n,co in enumerate(row)),K.zero);C[j][k]=co;C[k][j]=-co
CM=Matrix(C,12,K);CSS=CM.extract(range(6),range(6))
def inverse(M):
 n=M.rows;left=[list(row) for row in M.data];right=[[K(int(i==j)) for j in range(n)] for i in range(n)]
 for j in range(n):
  row=next(k for k in range(j,n) if left[k][j]);left[j],left[row]=left[row],left[j];right[j],right[row]=right[row],right[j];pivot=left[j][j];left[j]=[x/pivot for x in left[j]];right[j]=[x/pivot for x in right[j]]
  for k in range(n):
   if k==j:continue
   coef=left[k][j]
   if coef:left[k]=[a-coef*b for a,b in zip(left[k],left[j])];right[k]=[a-coef*b for a,b in zip(right[k],right[j])]
 out=Matrix(right,n,K);assert (M*out).equals(Matrix([[K(int(i==j)) for j in range(n)] for i in range(n)],n,K));return out
T=CM.extract(range(12),range(6))*inverse(CSS);assert CM.equals(T*CSS*T.transpose());print('MAIN_NATIVE_FULL_RANK6_PASS',flush=True)
a,b,c,d=Y;sf=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);frame=Matrix([[K(co) for co in row] for row in sf.tolist()],12,K);R=frame*T
rels=[[(j,k,R.data[4*j+k][col]) for j,k in product(range(4),repeat=2) if R.data[4*j+k][col]] for col in range(6)]
print('MAIN_NATIVE_RELATIONS_PASS',flush=True)
# Original quotient maps, with all original constraints independently checked by quotient().
data2={col:{4*j+k:co for j,k,co in rel} for col,rel in enumerate(rels)};m2,f2,p2=quotient(data2,16,K);assert len(f2)==10;print('MAIN_NATIVE_A2_PASS',flush=True)
data3={}
for i in range(4):
 for ell,rel in enumerate(rels):
  row={}
  for j,k,co in rel:
   for t,coef in m2[4*i+j].items():row[4*t+k]=row.get(4*t+k,K.zero)+co*coef
  data3[6*i+ell]={j:co for j,co in row.items() if co}
m3,f3,p3=quotient(data3,40,K);assert len(f3)==20;print('MAIN_NATIVE_A3_PASS',flush=True)
def word3(i,j,k):
 out={}
 for t,co in m2[4*i+j].items():
  for z,coef in m3[4*t+k].items():out[z]=out.get(z,K.zero)+co*coef
 return [out.get(z,K.zero) for z in range(20)]
def addcol(term,ls,lt):
 out=[];i,j=term
 for letter in range(4):
  rr=word3(i,j,letter);ll=word3(letter,i,j);lam=K(ls if letter<2 else lt);out.extend(a-lam*b for a,b in zip(rr,ll))
 return out
report={'scope':'Generic QQ(i)(u,A,B) identities only;notallfibers/noKoszulclaim','normal_quadrics':[]}
for name,terms,ls,lt in [('F',[(1,0),(2,3),(3,2)],1,-1),('iF',[(1,3),(2,0),(2,1)],s.I,-s.I)]:
 cols=[addcol(term,ls,lt) for term in terms];chosen=None
 for i in range(80):
  for j in range(i+1,80):
   det=cols[1][i]*cols[2][j]-cols[2][i]*cols[1][j]
   if det:chosen=(i,j,det);break
  if chosen:break
 assert chosen;i,j,det=chosen
 alpha=(-cols[0][i]*cols[2][j]+cols[2][i]*cols[0][j])/det;beta=(-cols[1][i]*cols[0][j]+cols[0][i]*cols[1][j])/det
 assert all(not(a+alpha*b+beta*c) for a,b,c in zip(*cols));r={'name':name,'terms':terms,'coefficients':['1',str(s.factor(K.to_sympy(alpha))),str(s.factor(K.to_sympy(beta)))]};report['normal_quadrics'].append(r);print('MAIN_NATIVE_NORMAL',r,flush=True)
Path('work/2054_diagonal_zero_native_main.json').write_text(json.dumps(report,indent=2)+'\n')
