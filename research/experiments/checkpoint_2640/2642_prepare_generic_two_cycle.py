"""Prepared next experiment: generic two-cycle ansatz, not executed proof."""
import sys,json,itertools,os,subprocess,time
from pathlib import Path
import sympy as s
start=time.monotonic();r=s.Symbol('r',real=True);l,m,n=s.symbols('l m n',real=True)
data=json.loads(Path('work/2626_y_line_actual_extra_family_sample.json').read_text())
R=s.Matrix([[s.sympify(co,locals={'r':r})for co in row]for row in data['actual_relation_basis']])
p=s.Matrix([1,s.I*l,m,s.I*n]);q=s.Matrix([1,-s.I*l,m,-s.I*n]);equations=[]
for pp,qq in [(p,q),(q,p)]:
 for col in range(6):
  value=s.cancel(sum(qq[i]*pp[j]*R[4*i+j,col]for i,j in itertools.product(range(4),repeat=2)))
  for part in s.expand(value).as_real_imag():
   numerator=s.cancel(part).as_numer_denom()[0]
   if numerator:equations.append(s.Poly(numerator,l,m,n,r,domain=s.QQ).as_expr())
source='ring rr=(0,r),(l,m,n),dp;\noption(redSB);\nideal J='+','.join(str(s.expand(e)).replace('**','^')for e in equations)+';\nideal G=slimgb(J);\nprint("GENERIC_TWO_CYCLE_CONJUGATE_ANSATZ");print(ncols(G));print(dim(G));print(G);quit;\n'
path=Path('work/2642_generic_two_cycle.sing');path.write_text(source)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30)
 Path('work/2642_generic_two_cycle_raw.txt').write_text(out.stdout+out.stderr)
 print('DISCOVERY_ONLY_CONJUGATE_ANSATZ',out.returncode,out.stdout[:4000],out.stderr,'seconds',time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired:print('GENERIC_TWO_CYCLE_ANSATZ_TIMEOUT',time.monotonic()-start,flush=True)
