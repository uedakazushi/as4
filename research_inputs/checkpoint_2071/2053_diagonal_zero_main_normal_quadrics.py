import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import quotient
u,A,B,Dvar=s.symbols('u A B Dvar',real=True);tau=u+1;Delta=tau**3+tau*(A+B)-A*B;C0=A*(B+1)+B*(tau*tau+tau+1)+tau*tau;DD=-C0/Delta
rec=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in rec['kernel']]);a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);val={0:A,1:B,2:tau,5:1,6:Dvar,10:B,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
C=C.applyfunc(s.cancel);assert all(not s.fraction(co)[1].free_symbols for co in C);order=[0,1,5,2,3,4];CP=C[order,order];M=CP[:3,3:];assert CP[:3,:3]==s.zeros(3) and CP[3:,3:]==s.zeros(3)
mdet=s.factor(M.det());print('MAIN_GENERIC_BIPARTITE_DET',mdet,flush=True);Minv=(M.adjugate()/mdet).applyfunc(s.cancel);CPI=s.zeros(6);CPI[:3,3:]=-Minv.T;CPI[3:,:3]=Minv;CSI=s.zeros(6)
for j in range(6):
 for k in range(6):CSI[order[j],order[k]]=CPI[j,k]
assert (C[:6,:6]*CSI-s.eye(6)).applyfunc(s.cancel)==s.zeros(6);R0=(frame*C[:,:6]*CSI).applyfunc(s.cancel);print('MAIN_GENERIC_SMALL_INVERSE_PASS',flush=True)
R=R0.subs(Dvar,DD).applyfunc(s.cancel);CC=C.subs(Dvar,DD);W=(frame*CC*frame.T).applyfunc(s.cancel);assert (W-R*CC[:6,:6]*R.T).applyfunc(s.cancel)==s.zeros(16);print('MAIN_GENERIC_RANK6_PASS',flush=True)
K=GaussianField((u,A,B));rels=[[(j,k,K.from_sympy(s.expand(R[4*j+k,col]))) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0] for col in range(6)]
data2={col:{4*j+k:co for j,k,co in rel} for col,rel in enumerate(rels)};m2,f2,p2=quotient(data2,16,K);assert len(f2)==10;print('MAIN_GENERIC_A2_PASS',flush=True)
data3={}
for i in range(4):
 for ell,rel in enumerate(rels):
  row={}
  for j,k,co in rel:
   for t,coef in m2[4*i+j].items():row[4*t+k]=row.get(4*t+k,K.zero)+co*coef
  data3[6*i+ell]={j:co for j,co in row.items() if co}
m3,f3,p3=quotient(data3,40,K);assert len(f3)==20;print('MAIN_GENERIC_A3_PASS',flush=True)
def word3(i,j,k):
 out={}
 for t,co in m2[4*i+j].items():
  for z,coef in m3[4*t+k].items():out[z]=out.get(z,K.zero)+co*coef
 return [out.get(z,K.zero) for z in range(20)]
def addcol(terms,ls,lt):
 out=[]
 for letter in range(4):
  row=[K.zero]*20
  for i,j in terms:
   rr=word3(i,j,letter);ll=word3(letter,i,j);lam=K.from_sympy(s.sympify(ls if letter<2 else lt))
   row=[a+b-lam*c for a,b,c in zip(row,rr,ll)]
  out.extend(row)
 return out
loc={'u':u,'A':A,'B':B}
def expr(co):
 def f(x):return s.sympify(str(x.n).replace('^','**'),locals=loc)/s.sympify(str(x.d).replace('^','**'),locals=loc)
 return s.factor(f(co.a)+s.I*f(co.b))
report={'scope':'Generic QQ(i)(u,A,B) identities only;notallfibers/noKoszulclaim','normal_quadrics':[]}
for name,terms,ls,lt in [('F',[(1,0),(2,3),(3,2)],1,-1),('iF',[(1,3),(2,0),(2,1)],s.I,-s.I)]:
 cols=[addcol([term],ls,lt) for term in terms];chosen=None
 for i in range(80):
  for j in range(i+1,80):
   det=cols[1][i]*cols[2][j]-cols[2][i]*cols[1][j]
   if det:chosen=(i,j,det);break
  if chosen:break
 assert chosen;i,j,det=chosen
 alpha=(-cols[0][i]*cols[2][j]+cols[2][i]*cols[0][j])/det;beta=(-cols[1][i]*cols[0][j]+cols[0][i]*cols[1][j])/det
 assert all(not(a+alpha*b+beta*c) for a,b,c in zip(*cols));r={'name':name,'terms':terms,'coefficients':['1',str(expr(alpha)),str(expr(beta))]};report['normal_quadrics'].append(r);print('MAIN_GENERIC_NORMAL',r,flush=True)
Path('work/2053_diagonal_zero_main_normal_quadrics.json').write_text(json.dumps(report,indent=2)+'\n')
