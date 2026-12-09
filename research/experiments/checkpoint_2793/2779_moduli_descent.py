import sys,json,time,itertools
from pathlib import Path
import sympy as s
from flint import fmpq
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
start=time.monotonic();src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS.py').read_text();src=src[:src.index('K=s.QQ_I.frac_field(x,r);ds=')];src=src.replace('ROOT=Path(__file__).resolve().parents[1]','ROOT=Path.cwd()');exec(compile(src,'<fresh_original_surface>','exec'),globals());print('FRESH_ORIGINAL_SURFACE_READY',time.monotonic()-start,flush=True)
a,beta=s.symbols('alpha beta',real=True);BA=GaussianMultivariateFunctionField(a,r);BM=GaussianMultivariateFunctionField(a,beta);weights=[0,1,1,2];cols=[1,2,3,3,4,2]
def shift(p):return BA.context.from_dict({(int(m[0]),int(m[0]+m[1])):co for m,co in p.to_dict().items()})
def image(co,power):
 v=GaussianMultivariateFraction(BA,shift(co.real),shift(co.imag),shift(co.den));v*=BA.from_sympy(r**power)
 for poly in [v.real,v.imag,v.den]:assert all(m[1]%3==0 for m in poly.to_dict()),('NOT_MODULI_INVARIANT',power,str(v))
 def divide3(poly):return BM.context.from_dict({(int(m[0]),int(m[1]//3)):co for m,co in poly.to_dict().items()})
 return GaussianMultivariateFraction(BM,divide3(v.real),divide3(v.imag),divide3(v.den))
Rcan=[[image(RR0[4*i+j][k],cols[k]-weights[i]-weights[j])for k in range(6)]for i,j in itertools.product(range(4),repeat=2)];print('ALL_96_ORIGINAL_RELATIONS_DESCENDED',time.monotonic()-start,flush=True)
Wcan=[]
for j,co in enumerate(W0):
 word=[];jj=j
 for _ in range(4):word.append(jj%4);jj//=4
 Wcan.append(image(co,2-sum(weights[t]for t in word)))
print('ALL_256_ORIGINAL_HIGHEST_COEFFICIENTS_DESCENDED',time.monotonic()-start,flush=True)
cy=json.loads(Path('work/2753_surface_exact_cycle.json').read_text());Pcan=[]
for p in cy['points']:
 pp=[]
 for j,(aa,bb)in enumerate(p):
  va=image(B.from_sympy(s.sympify(aa,locals={'x':x,'r':r,'I':s.I})),weights[j]);vb=image(B.from_sympy(s.sympify(bb,locals={'x':x,'r':r,'I':s.I})),weights[j]+1);pp.append([str(BM.to_sympy(va)),str(BM.to_sympy(vb))])
 Pcan.append(pp)
H1=beta*(a+3)*(a*a-1)-8;H2=beta*(a+1)*(a-1)**2-8;DD=2*(a-1)*H1*(H2+16)
output={'status':'EXACT_ORIGINAL_CANONICAL_MODULI_DESCENT_PASS','generator_weights':weights,'relation_column_weights':cols,'highest_scalar_power':2,'projection':['ab','ad','bd-beta*a^2','cd','dd-beta*ac','bb+bc+alpha*beta*a^2+beta*(alpha^2-1)*ac/4'],'R':[[str(BM.to_sympy(co))for co in row]for row in Rcan],'W':[str(BM.to_sympy(co))for co in Wcan],'points':Pcan,'point_square':str(DD),'candidate_open':str(beta*(a*a-1)*H1*H2),'seconds':time.monotonic()-start};Path('work/2779_moduli_descent.json').write_text(json.dumps(output,separators=(',',':'))+'\n');print('EXACT_CANONICAL_MODULI_DESCENT_PASS',time.monotonic()-start,flush=True)
