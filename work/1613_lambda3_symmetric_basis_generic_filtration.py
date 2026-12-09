import json,sys,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
exec(compile(Path('work/1611_lambda3_symmetric_global_apolar_basis.py').read_text(),'1611_global_basis','exec'))
points_rec=json.loads(Path('work/1605_lambda3_normalized_exact_points_report.json').read_text());L=K.from_sympy(s.sympify(points_rec['square'],locals={'q':q,'s':t}));F=NativeQuadraticFunctionField(K,L)
byname={row['name']:[NativeQuadraticFraction(F,K.from_sympy(s.sympify(co['a'],locals={'q':q,'s':t})),K.from_sympy(s.sympify(co['b'],locals={'q':q,'s':t})))for co in row['point']]for row in points_rec['points']}
p,qp,r,sp=[byname[n]for n in('p','q','r','s')];aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];points=[p,qp,r,sp,aa,bb]
coordinate_data={'coordinates':{1:[[K(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:[[co]for co in w]},'representatives':{1:[{j:K.one}for j in range(4)],2:Q,3:H,4:[H[0]]}}
prime=73;ii=27

def modpoly(poly):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*2**mon[0]*3**mon[1]for mon,co in poly.to_dict().items())%prime

def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
xs=int(s.sqrt_mod(modbase(L),prime));assert xs*xs%prime==modbase(L)
def sample(co):return(modbase(co.a)+xs*modbase(co.b))%prime
spaces={0:[],1:[p],2:[qp],3:[r],4:[sp],5:[aa],6:[p,bb],7:[aa,qp],8:[r,bb],9:[p,bb,aa],10:[aa,qp,r],11:[aa,qp,sp],12:[bb,r,sp],13:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,4),2:(0,1,1),3:(0,2,2),4:(0,3,3),5:(0,4,5),6:(1,5,6),7:(5,1,6),8:(3,5,8),9:(6,4,10),10:(7,2,11),11:(7,3,12),12:(8,3,9),13:(9,1,13)}
print('NATIVE_GENERIC_FILTRATION_INPUT_READY',time.monotonic()-start,flush=True)
report=certify(w,F,sample,prime,spaces,points,table,13,coordinate_data=coordinate_data);norms=report.pop('pivot_norms');report.update(status='PASS',scope='ExactgenericQQI(q,s)quadratic-cover13idealfiltrationonly;uniformdenominatorsandexceptionalfibersNOTproved.',pivot_norm_count=len(norms),elapsed_seconds=time.monotonic()-start)
Path('work/1613_lambda3_symmetric_basis_generic_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('NATIVE_GENERIC_THIRTEEN_IDEAL_FILTRATION_PASS',time.monotonic()-start,flush=True)
# Norm factor support is the next all-parameter obligation.
factors=set()
for co in norms:
 for pp in(co.real*co.real+co.imag*co.imag,co.den):
  if not pp:continue
  unit,ff=pp.factor()
  for factor,exponent in ff:factors.add(str(factor))
Path('work/1613_lambda3_symmetric_basis_norm_factors.json').write_text(json.dumps({'scope':'Genericpivotdenominatorfactors;NOTallparameterexclusionsorbadfibers.','factors':sorted(factors)},indent=2)+'\n');print('NATIVE_GENERIC_NORM_FACTORS',len(factors),flush=True)
