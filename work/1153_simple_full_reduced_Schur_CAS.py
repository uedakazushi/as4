import os,sys,json,subprocess,resource,time;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from concurrent.futures import ThreadPoolExecutor,as_completed
r=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());v=s.symbols('v:15');loc={str(q):q for q in v};polys=[s.sympify(q,locals=loc)for q in r['normalized_constraints']];P=s.sympify(r['SS_Pfaffian'],locals=loc);num,den=s.cancel(P).as_numer_denom();vars0=[v[j]for j in(1,3,5,6,7,8,10)];h,u,q=s.symbols('h u q');allvars=vars0+[h,u,q];folder=Path('work/1153_simple_full_reduced_Schur_CAS');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*allvars,domain=s.QQ).terms():
  word='*'.join(str(a)+('^'+str(e)if e>1 else'')for a,e in zip(allvars,mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
jobs=[]
for char in(0,1009):
 for name,su,inv in(('core',{},None),('sat_linear',{},v[1]-v[6]-1),('linear',{v[1]:v[6]+1},None),('branch1',{v[1]:v[6]+1,v[7]:1,v[10]:s.Rational(1,2)},None)):
  name=str(char)+'_'+name;pp=[s.expand(p.subs(su))for p in polys];pf=s.expand(num.subs(su));low=s.expand((v[1]*v[6]).subs(su));variables=[str(x)for x in vars0 if x not in su]+['h','u']+(['q']if inv is not None else[]);eq=[p for p in pp if p!=0]+[h*pf-1,u*low-1]+([q*inv-1]if inv is not None else[]);target=folder/(name+'_basis.txt');target.unlink(missing_ok=True);script='ring r='+str(char)+',('+','.join(variables)+'),dp;ideal J='+','.join(fmt(p)for p in eq)+';ideal G=slimgb(J);print("UNIT");reduce(poly(1),G)==0;print("DIM");dim(G);print("SIZE");ncols(G);if(ncols(G)<200){write("'+str(target.resolve())+'",string(G));}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("REDUCED_SCHUR_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);jobs.append((name,path))
def run(job):
 name,path=job;start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:res=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=30,preexec_fn=limit);ok=res.returncode==0 and'REDUCED_SCHUR_DONE'in res.stdout and not res.stderr.strip()and not any(x.lstrip().startswith('?')for x in res.stdout.splitlines());out=res.stdout+'\nSTDERR\n'+res.stderr
 except subprocess.TimeoutExpired:ok=False;out='TIMEOUT'
 (folder/(name+'.stdout')).write_text(out);print(name,'PASS'if ok else'FAIL',round(time.monotonic()-start,2),out[:120],flush=True)
with ThreadPoolExecutor(max_workers=3)as pool:
 for f in as_completed([pool.submit(run,j)for j in jobs]):f.result()
