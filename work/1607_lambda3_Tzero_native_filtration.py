import sys,json,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
start=time.monotonic();q,t=s.symbols('q s');ss=(1+q*q)/(1-q*q);K=GaussianMultivariateFunctionField(q);F=NativeQuadraticFunctionField(K,K.zero);original=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());w=[F(K.from_sympy(s.cancel(s.sympify(co,locals={'q':q,'s':t}).subs(t,ss))))for row in original['W']for co in row];p=[F.one,F.one,F.one,F(K.from_sympy(4*s.I*ss))];qp=p[:3]+[-p[3]];aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];cc=[F.zero,F.zero,F.one,F.zero];points=[aa,p,qp,bb,cc]
prime=73;ii=27;qvalue=pow(2,-1,prime)
def modpoly(poly):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(qvalue,mon[0],prime)for mon,co in poly.to_dict().items())%prime
def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
def sample(co):assert not co.b;return modbase(co.a)
spaces={0:[],1:[aa],2:[p],3:[qp],4:[aa,p],5:[qp,bb],6:[aa,p,qp],7:[aa,p,bb],8:[qp,bb,p],9:[qp,bb,aa],10:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,1),2:(0,1,3),3:(0,2,2),4:(1,1,5),5:(3,3,5),6:(4,2,7),7:(4,3,8),8:(5,1,9),9:(5,0,6),10:(6,3,10)}
print('TZERO_NATIVE_FILTRATION_INPUT_READY',time.monotonic()-start,flush=True);report=certify(w,F,sample,prime,spaces,points,table,10);norms=report.pop('pivot_norms');report.update(status='PASS',scope='ExactQQI(q)tenidealfiltrationonT0r=2q/(1-q²),s=(1+q²)/(1-q²);allfiberunitsnotyetchecked.',elapsed_seconds=time.monotonic()-start);Path('work/1607_lambda3_Tzero_native_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');factors=set()
for co in norms:
 for pp in(co.real*co.real+co.imag*co.imag,co.den):
  unit,ff=pp.factor()
  for factor,exponent in ff:factors.add(str(factor))
Path('work/1607_lambda3_Tzero_filtration_norm_factors.json').write_text(json.dumps({'scope':'Genericpivotnormfactors;notbadfibers.','factors':sorted(factors)},indent=2)+'\n');print('TZERO_TEN_IDEAL_FILTRATION_PASS',time.monotonic()-start,'FACTORS',sorted(factors),flush=True)
