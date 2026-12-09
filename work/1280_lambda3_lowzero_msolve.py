import sys,json,os,subprocess,resource,time
sys.path.insert(0,'code')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];loc={str(x):x for x in v};Q=[]
for name in('odd_quadratics','even_quadratics'):
 for p in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text())['quadratic_polynomials']:Q.append(s.sympify(p,locals=loc))
folder=Path('work/1280_lambda3_lowzero_msolve');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';jobs=[('onezero',{v[0]:0,v[1]:1}),('twozero',{v[0]:0,v[1]:0,v[6]:1}),('allzero',{v[0]:0,v[1]:0,v[6]:0})]
def run(job):
 name,su=job;variables=[x for x in v if x not in su];P=s.expand(D['pfaffian'].as_expr().subs(su));pp=[s.expand(p.as_expr().subs(su))for p in D['bordered_generators']]+[s.expand(p.subs(su))for p in Q];pp.append(s.expand(P*(v[6]if name=='onezero'else 1)))
 def fmt(p):
  out=[]
  for m,c in s.Poly(p,*variables,domain=s.QQ).terms():
   word='*'.join(str(x)+('^'+str(e)if e>1 else'')for x,e in zip(variables,m)if e);out.append(str(c)+('*'+word if word else''))
  return '+'.join(out).replace('+-','-')or'0'
 path=folder/(name+'.in');path.write_text(','.join(map(str,variables))+'\n1000000007\n'+',\n'.join(fmt(p)for p in pp)+'\n');target=folder/(name+'.out');target.unlink(missing_ok=True);start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0','-S'],env=env,capture_output=True,text=True,timeout=90,preexec_fn=limit);out=rr.stdout+'\nSTDERR\n'+rr.stderr;print(name,'RETURN',rr.returncode,'SECONDS',round(time.monotonic()-start,2),'BYTES',target.stat().st_size if target.exists()else 0,out[-1300:],flush=True)
 except subprocess.TimeoutExpired as exc:out=(exc.stdout or b'').decode(errors='replace')+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=3)as pool:
 for f in as_completed([pool.submit(run,j)for j in jobs]):f.result()
