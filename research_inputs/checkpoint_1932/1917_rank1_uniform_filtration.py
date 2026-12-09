import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from rank1_apolar_unit_pivot_search import certify,NonUnitPivotError
mode=sys.argv[1] if len(sys.argv)>1 else 'u'
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);u,v=s.symbols('u v',real=True);K=GaussianMultivariateFunctionField(u,v);F=NativeQuadraticFunctionField(K,K.zero);vals={0:1,1:1,2:-2*u,5:u,8:-1,9:v,11:1};
if mode=='p0':vals={2:-2,5:1,8:-1,9:v,11:1}
C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
w=list((D['frame']*C*D['frame'].T).applyfunc(s.expand));base=(1-2*v+4*u*u)*((1-2*v)**2+4*u*u);allowed=K((v*v+1) if mode=='p0' else base*(u if mode=='u' else 1-2*v)).real

def polyunit(pp):
 assert pp
 while pp.total_degree()>0:
  g=pp.gcd(allowed);assert g.total_degree()>0,('EXTRA_UNIT',str(pp));pp=pp//g

def unit(co):
 try:polyunit(co.den);polyunit(co.real*co.real+co.imag*co.imag)
 except AssertionError as error:raise NonUnitPivotError(str(error))
prime=73;ii=27;sample_u=1;sample_v=0

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(sample_u,mon[0],prime)*pow(sample_v,mon[1],prime) for mon,co in pp.to_dict().items())%prime

def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),5:(4,0,12),7:(5,1,11),8:(0,3,8),10:(8,1,12),11:(10,0,7),12:(4,3,10),15:(7,3,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
print('CONSTANT_W_COORDINATES',[(j,str(co)) for j,co in enumerate(w) if co!=0 and not co.free_symbols],flush=True)
fil=certify(w,F,sample,prime,spaces,points,table,15,unit_callback=unit,flattening_pivots={4:([59],[0])});fil.pop('pivot_norms');Path('work/1917_rank1_uniform_filtration_'+mode+'.json').write_text(json.dumps(fil,indent=2)+'\n');print('PASS_UNIFORM_FILTRATION',mode,flush=True)
