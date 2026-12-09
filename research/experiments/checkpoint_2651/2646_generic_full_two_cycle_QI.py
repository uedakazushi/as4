"""Generic affine two-cycles without the conjugate-coordinate ansatz; discovery only."""
import sys,json,itertools,os,subprocess,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();r=s.Symbol('r',real=True);variables=s.symbols('p1 p2 p3 q1 q2 q3');K=s.QQ_I.frac_field(r);R,*g=ring(variables,K)
data=json.loads(Path('work/2626_y_line_actual_extra_family_sample.json').read_text());coefs=[[K.from_sympy(s.sympify(c,locals={'r':r}))for c in row]for row in data['actual_relation_basis']]
p=[R.one]+g[:3];q=[R.one]+g[3:];equations=[]
for pp,qq in [(p,q),(q,p)]:
 for col in range(6):equations.append(sum((qq[i]*pp[j]*coefs[4*i+j][col]for i,j in itertools.product(range(4),repeat=2)),R.zero))
def polycoef(poly):
 terms=[]
 for (e,),co in poly.terms():
  a,b=co.x,co.y;piece='('+str(a)+'+('+str(b)+')*ii)'
  if e:piece+='*r^'+str(e)
  terms.append(piece)
 return '('+'+'.join(terms or ['0'])+')'
B=GaussianMultivariateFunctionField(r)
def rp(poly):
 return '('+'+'.join('('+str(c)+')*r^'+str(int(mon[0]))for mon,c in poly.to_dict().items())+')' if poly else '0'
def number(co):
 c=B.from_fraction_field(K,co);return '('+rp(c.real)+'+ii*'+rp(c.imag)+')/('+rp(c.den)+')'
def polynomial(poly):
 terms=[]
 for mon,co in poly.items():
  term='('+number(co)+')'
  for var,e in zip(variables,mon):
   if e:term+='*'+str(var)+'^'+str(e)
  terms.append(term)
 return '+'.join(terms or ['0'])
source='ring rr=(0,r),('+','.join(map(str,variables))+',ii),dp;\noption(redSB);\nideal ctrl=ii^2+1;ideal cg=std(ctrl);print("QI_QUOTIENT_CONTROL");print(reduce(ii^2+1,cg));\nideal J='+','.join(polynomial(p)for p in equations)+',ii^2+1;\nideal G=slimgb(J);\nprint("GENERIC_FULL_TWO_CYCLE");print(ncols(G));print(dim(G));print(G);quit;\n'
path=Path('work/2646_generic_full_two_cycle_QI.sing');path.write_text(source);print('FULL_TWO_CYCLE_INPUT',len(source),'seconds',time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 res=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45)
 Path('work/2646_generic_full_two_cycle_QI_raw.txt').write_text(res.stdout+res.stderr)
 print('DISCOVERY_ONLY_FULL_AFFINE_TWO_CYCLE',res.returncode,res.stdout[:6000],res.stderr,'seconds',time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:
 Path('work/2646_generic_full_two_cycle_QI_raw.txt').write_bytes((e.stdout or b'')+(e.stderr or b''));print('GENERIC_FULL_TWO_CYCLE_TIMEOUT',time.monotonic()-start,flush=True)
