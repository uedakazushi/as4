import json,sys,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();q,t=s.symbols('q s');loc={'q':q,'s':t};K=GaussianMultivariateFunctionField(q,t);rec=json.loads(Path('work/1598_lambda3_b_stable_native_exact_points.json').read_text());L=K.from_sympy(s.sympify(rec['square'],locals=loc));F=NativeQuadraticFunctionField(K,L)
points=[]
for row in rec['points']:
 pp=[NativeQuadraticFraction(F,K.from_sympy(s.sympify(co['a'],locals=loc)),K.from_sympy(s.sympify(co['b'],locals=loc)))for co in row]
 assert pp[3];points.append([co/pp[3]for co in pp])
p,qp,r,sp=points;aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];points+=[aa,bb]
source=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());w=[F(K.from_sympy(s.sympify(co,locals=loc)))for row in source['W']for co in row]
prime=73;ii=27

def modpoly(poly):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*2**mon[0]*3**mon[1]for mon,co in poly.to_dict().items())%prime

def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
xs=int(s.sqrt_mod(modbase(L),prime));assert xs*xs%prime==modbase(L)
def sample(co):return(modbase(co.a)+xs*modbase(co.b))%prime
spaces={0:[],1:[p],2:[qp],3:[r],4:[sp],5:[aa],6:[p,bb],7:[aa,qp],8:[r,bb],9:[p,bb,aa],10:[aa,qp,r],11:[aa,qp,sp],12:[bb,r,sp],13:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,4),2:(0,1,1),3:(0,2,2),4:(0,3,3),5:(0,4,5),6:(1,5,6),7:(5,1,6),8:(3,5,8),9:(6,4,10),10:(7,2,11),11:(7,3,12),12:(8,3,9),13:(9,1,13)}
print('NATIVE_GENERIC_FILTRATION_INPUT_READY',time.monotonic()-start,flush=True)
report=certify(w,F,sample,prime,spaces,points,table,13);norms=report.pop('pivot_norms');report.update(status='PASS',scope='ExactgenericQQI(q,s)quadratic-cover13idealfiltrationonly;uniformdenominatorsandexceptionalfibersNOTproved.',pivot_norm_count=len(norms),elapsed_seconds=time.monotonic()-start)
Path('work/1600_lambda3_native_quadratic_generic_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('NATIVE_GENERIC_THIRTEEN_IDEAL_FILTRATION_PASS',time.monotonic()-start,flush=True)
# Norm factor support is the next all-parameter obligation.
factors=set()
for co in norms:
 for pp in(co.real*co.real+co.imag*co.imag,co.den):
  if not pp:continue
  unit,ff=pp.factor()
  for factor,exponent in ff:factors.add(str(factor))
Path('work/1600_lambda3_generic_filtration_norm_factors.json').write_text(json.dumps({'scope':'Genericpivotdenominatorfactors;NOTallparameterexclusionsorbadfibers.','factors':sorted(factors)},indent=2)+'\n');print('NATIVE_GENERIC_NORM_FACTORS',len(factors),flush=True)
