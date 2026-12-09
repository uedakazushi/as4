import sys,json,os,subprocess,resource,time
sys.path.insert(0,'code')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
v=s.symbols('v:15');h,u=s.symbols('h u');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];allvars=odd+[v[1],v[6],h,u];loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());polys=[s.sympify(p,locals=loc)for p in rec['constraints']];P=s.cancel(s.sympify(rec['SS_Pfaffian'],locals=loc)).as_numer_denom()[0];folder=Path('work/1248_lambda3_msolve');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def fmt(p):
 out=[]
 for mon,co in s.Poly(s.expand(p),*allvars,domain=s.QQ).terms():
  word='*'.join(str(x)+('^'+str(e)if e>1 else'')for x,e in zip(allvars,mon)if e);out.append(str(co)+('*'+word if word else''))
 return '+'.join(out).replace('+-','-')or'0'
jobs=[('generic_sat',False,True),('F0_sat',True,True),('generic_aux',False,False)]
def run(job):
 name,F0,sat=job;su={v[0]:1,**({v[6]:v[1]-1}if F0 else{})};pp=[s.expand(p.subs(su))for p in polys];pf=s.expand(P.subs(su));low=v[1]*(v[1]-1)if F0 else v[1]*v[6];variables=odd+[v[1]]+([]if F0 else[v[6]])
 if sat:pp.append(pf*low)
 else:pp.extend([h*pf-1,u*low-1]);variables.extend((h,u))
 path=folder/(name+'.in');path.write_text(','.join(map(str,variables))+'\n1009\n'+',\n'.join(fmt(p)for p in pp)+'\n');target=folder/(name+'.out');target.unlink(missing_ok=True);cmd=['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0']+(['-S']if sat else[]);start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  r=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);out=r.stdout+'\nSTDERR\n'+r.stderr;print(name,'RETURN',r.returncode,'SECONDS',round(time.monotonic()-start,2),'OUTBYTES',target.stat().st_size if target.exists()else 0,out[-1000:],flush=True)
 except subprocess.TimeoutExpired as exc:out=(exc.stdout or b'').decode(errors='replace')+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=3)as pool:
 for f in as_completed([pool.submit(run,j)for j in jobs]):f.result()
