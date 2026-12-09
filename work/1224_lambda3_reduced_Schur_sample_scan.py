import sys,json,os,subprocess,time,resource
sys.path.insert(0,'code')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());v=s.symbols('v:15');loc={str(x):x for x in v};polys=[s.sympify(p,locals=loc)for p in rec['constraints']];P=s.cancel(s.sympify(rec['SS_Pfaffian'],locals=loc)).as_numer_denom()[0];h,u=s.symbols('h u');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];variables=odd+[v[1],v[6],h,u];folder=Path('work/1224_lambda3_reduced_Schur');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(p):
 parts=[]
 for mon,co in s.Poly(s.expand(p),*variables,domain=s.QQ).terms():
  word='*'.join(str(a)+('^'+str(e)if e>1 else'')for a,e in zip(variables,mon)if e);parts.append(str(co)+('*'+word if word else''))
 return '+'.join(parts).replace('+-','-')or'0'
jobs=[]
for k,pair in enumerate(((2,3),(1,1),(1,2),(2,1),(-1,1),(2,-1))):
 jobs.append(('sample'+str(k),1009,{v[0]:1,v[1]:pair[0],v[6]:pair[1]},'slimgb',25))
for char,method in((1009,'slimgb'),(1009,'std'),(0,'slimgb')):jobs.append(('generic_'+str(char)+'_'+method,char,{v[0]:1},method,40))
def run(job):
 name,char,su,method,limitseconds=job;pp=[s.expand(p.subs(su))for p in polys];pf=s.expand(P.subs(su));eq=[p for p in pp if p!=0]+[h*pf-1];vs=[a for a in odd+[v[1],v[6],h]if a not in su]
 if v[1]not in su:eq.append(u*v[1]*v[6]-1);vs.append(u)
 target=folder/(name+'_basis.txt');target.unlink(missing_ok=True);script='ring r='+str(char)+',('+','.join(map(str,vs))+'),dp;ideal J='+','.join(fmt(p)for p in eq)+';ideal G='+method+'(J);print("UNIT");reduce(poly(1),G)==0;print("DIM");dim(G);print("SIZE");ncols(G);if(ncols(G)<150){write("'+str(target.resolve())+'",string(G));}print("REDUCED_LAMBDA3_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);start=time.monotonic()
 def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=limitseconds,preexec_fn=limits);out=rr.stdout+'\nSTDERR\n'+rr.stderr;ok=rr.returncode==0 and'REDUCED_LAMBDA3_DONE'in rr.stdout and not rr.stderr.strip()and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());print(name,'PASS'if ok else'FAIL','LOW',{str(k):str(a)for k,a in su.items()},'SECONDS',round(time.monotonic()-start,2),out[:100],flush=True)
 except subprocess.TimeoutExpired:out='TIMEOUT';print(name,out,round(time.monotonic()-start,2),flush=True)
 (folder/(name+'.stdout')).write_text(out)
with ThreadPoolExecutor(max_workers=3)as pool:
 for f in as_completed([pool.submit(run,job)for job in jobs]):f.result()
