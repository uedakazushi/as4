import sys,os,json,subprocess,time,resource
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');R=D['ring'];v=D['variables'];sv=D['symbols'];su={0:1,1:1,2:1,6:0}
def sub(p):
 for j,a in su.items():p=p.compose(v[j],R(a))
 return p
polys={}
for p in D['generators']:
 p=sub(p)
 if p:p=p.monic();polys[tuple(p.terms())]=p
folder=Path('work/1177_fullflag_boundary_QQ');folder.mkdir(exist_ok=True);extra=[]
for name in('first_d2','first_d3'):
 data=json.loads(Path('certificates/finite_three_simple_full_flag_saturation/'+name+'.json').read_text())
 for q in data['quadratic_polynomials']:
  p=sub(R.from_expr(s.sympify(q,locals={str(x):x for x in sv})))
  if p:extra.append(str(p).replace('**','^'))
items=[str(p).replace('**','^')for p in polys.values()]+extra+['h*('+str(sub(D['pfaffian'])).replace('**','^')+')-1'];variables=[str(x)for j,x in enumerate(sv)if j not in su]+['h'];target=folder/'basis.txt';target.unlink(missing_ok=True);script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("BOUNDARY_DONE");quit;';path=folder/'boundary.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
t=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=40,preexec_fn=limit);out=rr.stdout+'\nSTDERR\n'+rr.stderr;ok=rr.returncode==0 and'BOUNDARY_DONE'in rr.stdout and not rr.stderr.strip()and not any(x.lstrip().startswith('?')for x in rr.stdout.splitlines());print(ok,round(time.monotonic()-t,2),out,flush=True)
except subprocess.TimeoutExpired:out='TIMEOUT';print(out,flush=True)
(folder/'stdout.txt').write_text(out)
