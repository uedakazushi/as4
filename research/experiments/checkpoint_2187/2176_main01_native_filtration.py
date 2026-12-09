import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ns={};exec(Path('work/2169_main01_candidate.py').read_text().split('H,_=hilbert')[0],ns);frame=DM.from_Matrix(ns['data']['frame']).convert_to(ns['K']);W=frame.matmul(ns['CC']).matmul(frame.transpose()).to_Matrix();dummy=s.Symbol('dummy',real=True);K0=GaussianMultivariateFunctionField(dummy);F=NativeQuadraticFunctionField(K0,K0.zero);data=json.load(open('research_inputs/scalar_quarter_two_point_unbalanced_double_curve_zero_filtration.json'));filtration={int(j):tuple(e) for j,e in data['filtration'].items()};points=[[F(s.sympify(co)) for co in row]for row in data['points']];spaces={0:[]}|{j:[[F(s.sympify(co)) for co in row]for row in data['subspaces'][str(j)]]for j in filtration}
def unit(co):
 assert co and co.den.total_degree()==0 and(not co.real or co.real.total_degree()==0) and(not co.imag or co.imag.total_degree()==0)
prime=73;ii=27
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime) for mon,co in pp.to_dict().items())%prime
def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
r=certify(list(W),F,sample,prime,spaces,points,filtration,data['full'],unit_callback=unit,unit_pivot_search=True);norms=r.pop('pivot_norms');r['verified_constant_norm_count']=len(norms);Path('work/2176_main01_native_filtration.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS MAIN01_NINE_IDEAL_KOSZUL_FILTRATION_INDEPENDENT_NATIVE',flush=True)
