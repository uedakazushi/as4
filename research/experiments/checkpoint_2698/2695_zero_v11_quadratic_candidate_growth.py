"""Actual original u11=0 candidate branch; full Pfaffian/cyclic replay before growth."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix
from exact_multivariate_hilbert import hilbert
start=time.monotonic();r=s.Symbol('r',real=True);z=s.Symbol('z',real=True);B=GaussianMultivariateFunctionField(r);F=NativeQuadraticFunctionField(B,B.from_sympy(r**3*(16-r**3)))
def val(co):return F(B.from_sympy(co))
v=[F.zero]*12;v[0]=F.zero;v[1]=F(2);v[2]=val(r/2);v[3]=val(2/r);v[4]=val(-r**3/16-s.Rational(1,2));v[5]=val(-3*r/2);v[6]=val(r/2);v[7]=F.zero;v[8]=val(-r**3/8-1);v[9]=val(-r*r/8);v[10]=F.generator/8;v[11]=F.zero
literal=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()));N=s.Matrix([[s.sympify(c,locals={'z':z})for c in row]for row in literal['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8];N=N.subs(z,-r*r/4)
CC=[[F.zero]*12 for unused in range(12)]
for row,(j,k)in enumerate(PAIRS):CC[j][k]=sum((val(N[row,a])*v[a]for a in range(12)),F.zero);CC[k][j]=-CC[j][k]
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P
K=s.QQ_I.frac_field(r);print('ACTUAL_ZERO_CHART_P',s.factor(K.to_sympy(B.to_fraction_field(K,P.a))),s.factor(K.to_sympy(B.to_fraction_field(K,P.b))),flush=True)
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('NONZERO_ORIGINAL_PF',i,j)
def mat(rows,ncols):return Matrix(rows,ncols,F)
def inverse(M):
 n=M.rows;L=[list(row)for row in M.data];R=[[F(int(i==j))for j in range(n)]for i in range(n)]
 for c in range(n):
  j=next(j for j in range(c,n)if L[j][c]);L[c],L[j]=L[j],L[c];R[c],R[j]=R[j],R[c];p=L[c][c];L[c]=[a/p for a in L[c]];R[c]=[a/p for a in R[c]]
  for j in range(n):
   if j!=c:
    p=L[j][c]
    if p:L[j]=[a-p*b for a,b in zip(L[j],L[c])];R[j]=[a-p*b for a,b in zip(R[j],R[c])]
 out=mat(R,n);assert(M*out).equals(mat([[F(int(i==j))for j in range(n)]for i in range(n)],n));return out
A=mat([row[:6]for row in CC[:6]],6);T=mat([row[:6]for row in CC],6)*inverse(A);C=mat(CC,12);assert(T*A*T.transpose()).equals(C)
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c-r*r*a*c/4]],*[s.I*q for q in WEDGES]);frame=mat([[val(co)for co in row]for row in frame0.tolist()],12);R=frame*T;WW=frame*C*frame.transpose();W=[co for row in WW.data for co in row];assert all(W[RIGHT[j]]+val(s.I)*W[j]==F.zero for j in range(256));print('ACTUAL_ZERO_CHART_ALL15PF_RANK6_256CYCLIC_PASS',time.monotonic()-start,flush=True)
primal=[[(i,j,R.data[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if R.data[4*i+j][k]]for k in range(6)];H,steps=hilbert(primal,F,5);print('ACTUAL_ZERO_CHART_GENERIC_H',H,time.monotonic()-start,flush=True)
Path('work/2695_zero_v11_quadratic_candidate_growth.json').write_text(json.dumps({'status':'ACTUAL_ORIGINAL_CANDIDATE_AND_GENERIC_GROWTH','square':'r³(16-r³)','compact_reduced_v':[str(x)for x in v],'H':H,'steps':steps,'seconds':time.monotonic()-start,'scope':'One generic l!=0 branch. Original candidate coverage and all closed AS status are separate.'},separators=(',',':'))+'\n')
