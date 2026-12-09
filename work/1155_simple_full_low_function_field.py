import os,sys,json,subprocess,resource,time;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from concurrent.futures import ThreadPoolExecutor,as_completed
r=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());v=s.symbols('v:15');h=s.Symbol('h');vars0=[v[j]for j in(1,3,5,6,7,8,10)]+[h];loc={str(q):q for q in vars0};polys=[s.sympify(q,locals=loc)for q in r['normalized_constraints']];P=s.cancel(s.sympify(r['SS_Pfaffian'],locals=loc)).as_numer_denom()[0];folder=Path('work/1155_simple_full_low_function_field');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*vars0,domain=s.QQ).terms():
  word='*'.join(str(a)+('^'+str(e)if e>1 else'')for a,e in zip(vars0,mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def run(usepf):
 name='withP'if usepf else'withoutP';variables=['v3','v5','v7','v8','v10']+(['h']if usepf else[]);eq=polys+([h*P-1]if usepf else[]);target=folder/(name+'_lift.txt');target.unlink(missing_ok=True);script='ring r=(0,v1,v6),('+','.join(variables)+'),dp;ideal J='+','.join(fmt(pp)for pp in eq)+';ideal G=slimgb(J);print("UNIT");reduce(poly(1),G)==0;print("SIZE");ncols(G);if(reduce(poly(1),G)==0){matrix T=lift(J,ideal(1));matrix Z=matrix(J)*T-matrix(ideal(1));for(int j=1;j<=nrows(Z);j++){for(int k=1;k<=ncols(Z);k++){if(Z[j,k]!=0){ERROR("Lift identity");}}}write("'+str(target.resolve())+'",string(T));print("LIFT_ROWS");nrows(T);}print("FUNCTION_FIELD_SCHUR_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:res=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=60,preexec_fn=limit);out=res.stdout+'\nSTDERR\n'+res.stderr;ok=res.returncode==0 and'FUNCTION_FIELD_SCHUR_DONE'in res.stdout and not res.stderr.strip()and not any(q.lstrip().startswith('?')for q in res.stdout.splitlines())
 except subprocess.TimeoutExpired:out='TIMEOUT';ok=False
 (folder/(name+'.stdout')).write_text(out);print(name,'PASS'if ok else'FAIL',round(time.monotonic()-start,2),out[:500],flush=True)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in(False,True)]):f.result()
