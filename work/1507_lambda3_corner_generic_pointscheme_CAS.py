import json,sys,os,subprocess,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField
u=s.Symbol('u');x=s.symbols('x1 x2 x3');F=GaussianRationalFunctionField(u);K=s.QQ_I.frac_field(u);R,*_=ring(x,K);rec=json.loads(Path('work/1505_lambda3_corner_generic_pointscheme_data.json').read_text());out=[]
def polynum(p):
 return '+'.join('(number('+str(c.numerator)+')/number('+str(c.denominator)+'))'+('*u^'+str(j)if j else'')for j,c in enumerate(p.coeffs())if c)or'0'
for text in rec['polynomials']:
 pp=R.from_expr(s.sympify(text,locals={str(q):q for q in[u,*x]}));terms=[]
 for mon,co in pp.terms():
  val=F.from_sympy(K.to_sympy(co));term='(('+polynum(val.real)+')+ii*('+polynum(val.imag)+'))/number('+polynum(val.den)+')'
  for var,e in zip(x,mon):
   if e:term+='*'+str(var)+('^'+str(e)if e!=1 else'')
  terms.append('('+term+')')
 out.append('+'.join(terms))
base='work/1507_lambda3_corner_generic_pointscheme';script='ring T=(0,u),(x1,x2,x3,ii),lp;short=0;ideal J='+','.join(out+['ii^2+1'])+';ideal G=std(J);print("CORNER_GENERIC_POINTSCHEME");dim(G);vdim(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=120);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);print('GENERIC_POINTSCHEME_DONE',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[:1200],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('GENERIC_POINTSCHEME_TIMEOUT',flush=True)
