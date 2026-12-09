import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
rec=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u,r=s.symbols('u r',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in rec['kernel']]);a,b,c,d=Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,(u+1)*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);val={0:1,6:r,10:u+1,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
W=(frame*C*frame.T).applyfunc(s.cancel);RR=(frame*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);assert (W-RR*C[:6,:6]*RR.T).applyfunc(s.cancel)==s.zeros(16);print('BOUNDARY_FULL_RANK6_FACTOR_PASS',flush=True)
K=GaussianMultivariateFunctionField(u,r);F=NativeQuadraticFunctionField(K,K.zero);allowed=K(u*(u+1)*(u+2)*r).real

def polyunit(pp):
 assert pp
 while pp.total_degree()>0:
  common=pp.gcd(allowed)
  if common.total_degree()==0:raise NonUnitPivotError(('Unexpectedparameterfactor',str(pp)))
  pp=pp//common

def unit(co):polyunit(co.den);polyunit(co.real*co.real+co.imag*co.imag)
prime=73;ii=27

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime) for mon,co in pp.to_dict().items())%prime

def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),5:(4,0,10),6:(4,1,9),7:(6,0,14),8:(0,3,8),9:(8,0,6),10:(8,1,5),14:(10,2,7),15:(14,0,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
try:
 fil=certify(list(W),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
 for co in norms:
  for pp in [co.real*co.real+co.imag*co.imag,co.den]:
   for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
 fil['all_norm_factors']=sorted(factors);fil['verified_norm_count']=len(norms);fil['status']='ALL_FIBERS_PASS';print('D0_BOUNDARY_UNIFORM_ALL_PARAMETERS_PASS',factors,flush=True)
except Exception as error:fil={'status':'UNRESOLVED','error':type(error).__name__+':'+str(error)[-1500:]};print('D0_BOUNDARY_UNRESOLVED',fil,flush=True)
Path('work/2036_diagonal_zero_boundary_uniform.json').write_text(json.dumps(fil,indent=2)+'\n')
