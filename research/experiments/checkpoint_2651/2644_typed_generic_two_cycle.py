"""Typed QQ(i)(r) splitting avoids symbolic real/imaginary expression blow-up."""
import sys,json,itertools,os,subprocess,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();r=s.Symbol('r',real=True);ll,mm,nn=s.symbols('l m n',real=True)
K=s.QQ_I.frac_field(r);Q=s.QQ.frac_field(r);A,l,m,n=ring((ll,mm,nn),K);B=GaussianMultivariateFunctionField(r);R3,_,_,_=ring((ll,mm,nn),Q)
data=json.loads(Path('work/2626_y_line_actual_extra_family_sample.json').read_text());coefs=[[K.from_sympy(s.sympify(c,locals={'r':r}))for c in row]for row in data['actual_relation_basis']]
p=[A.one,K.convert(s.I)*l,m,K.convert(s.I)*n];q=[A.one,-K.convert(s.I)*l,m,-K.convert(s.I)*n]
def expr(poly):return sum(s.Rational(int(c.numerator),int(c.denominator))*r**int(mon[0])for mon,c in poly.to_dict().items())
equations=[]
for pp,qq in [(p,q),(q,p)]:
 for col in range(6):
  poly=sum((qq[i]*pp[j]*coefs[4*i+j][col]for i,j in itertools.product(range(4),repeat=2)),A.zero)
  real,imag=R3.zero,R3.zero
  for mon,co in poly.items():
   c=B.from_fraction_field(K,co);den=expr(c.den)
   if c.real:real+=R3.from_dict({mon:Q.from_sympy(expr(c.real)/den)})
   if c.imag:imag+=R3.from_dict({mon:Q.from_sympy(expr(c.imag)/den)})
  for part in [real,imag]:
   if part:
    numerator=s.together(part.as_expr()).as_numer_denom()[0];assert s.expand(numerator.subs({r:-2,ll:1,mm:1,nn:1}))==0;equations.append(s.expand(numerator))
print('TYPED_TWO_CYCLE_INPUT_READY',len(equations),time.monotonic()-start,flush=True)
source='ring rr=(0,r),(l,m,n),dp;\noption(redSB);\nideal J='+','.join(str(e).replace('**','^')for e in equations)+';\nideal G=slimgb(J);\nprint("GENERIC_CONJUGATE_TWO_CYCLE");print(ncols(G));print(dim(G));print(G);quit;\n'
path=Path('work/2644_typed_generic_two_cycle.sing');path.write_text(source)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 res=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 Path('work/2644_typed_generic_two_cycle_raw.txt').write_text(res.stdout+res.stderr)
 print('DISCOVERY_ONLY_CONJUGATE_ANSATZ',res.returncode,res.stdout,res.stderr,'seconds',time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired:print('TYPED_TWO_CYCLE_CAS_TIMEOUT',time.monotonic()-start,flush=True)
