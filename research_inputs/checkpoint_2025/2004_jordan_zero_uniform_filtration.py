import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d]);p,q=s.symbols('p q',real=True);L=p+q+p*q
val={0:1,1:p,5:q,6:q*L/p,10:p/q,11:1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);K=GaussianMultivariateFunctionField(p,q);F=NativeQuadraticFunctionField(K,K.zero);allowed=K(p*q*L).real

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
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),8:(0,3,8),9:(8,0,12),12:(4,3,9),13:(12,0,14),14:(12,1,13),15:(14,0,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
try:
 fil=certify(list(W),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
 for co in norms:
  for pp in [co.real*co.real+co.imag*co.imag,co.den]:
   for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
 fil['all_norm_factors']=sorted(factors);fil['verified_norm_count']=len(norms);fil['status']='ALL_FIBERS_PASS';print('JORDAN_ZERO_UNIFORM_ALL_PARAMETERS_PASS',factors,flush=True)
except Exception as error:fil={'status':'UNRESOLVED','error':type(error).__name__+':'+str(error)[-1000:]};print('JORDAN_ZERO_UNIFORM_UNRESOLVED',fil,flush=True)
Path('work/2004_jordan_zero_uniform_filtration.json').write_text(json.dumps(fil,indent=2)+'\n')
