import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
ns={};exec(Path('work/1989_toric_S0_candidate.py').read_text().split('for col in range(6)')[0],ns);q=ns['q'];K=GaussianMultivariateFunctionField(q);F=NativeQuadraticFunctionField(K,K.zero);allowed=K(q).real

def polyunit(pp):
 assert pp
 while pp.total_degree()>0:
  common=pp.gcd(allowed)
  if common.total_degree()==0:raise NonUnitPivotError(('Unexpectedparameterfactor',str(pp)))
  pp=pp//common

def unit(co):polyunit(co.den);polyunit(co.real*co.real+co.imag*co.imag)
prime=73;ii=27

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(2,mon[0],prime) for mon,co in pp.to_dict().items())%prime

def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),6:(4,1,12),7:(6,0,11),8:(0,3,8),9:(8,0,12),11:(9,1,7),12:(4,3,9),15:(7,3,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
fil=certify(list(ns['W']),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
for co in norms:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
fil['all_norm_factors']=sorted(factors);fil['verified_norm_count']=len(norms);Path('work/1991_toric_S0_uniform_filtration.json').write_text(json.dumps(fil,indent=2)+'\n');print('PASS ALLq_NONZERO_TORIC_S0_KOSZUL_FILTRATION',flush=True)
