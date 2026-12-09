import sys,json,os,subprocess,time,resource
sys.path.insert(0,'code')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
v=s.symbols('v:15');h=s.Symbol('h');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];allvars=odd+[v[1],v[6],h];loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());polys=[s.expand(s.sympify(p,locals=loc).subs(v[0],1))for p in rec['constraints']];P=s.expand(s.cancel(s.sympify(rec['SS_Pfaffian'],locals=loc)).as_numer_denom()[0].subs(v[0],1));hom=[s.expand(p-p.subs(dict.fromkeys(odd,0)))for p in polys];folder=Path('work/1225_lambda3_relative_linear');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(p):
 out=[]
 for mon,co in s.Poly(p,*allvars,domain=s.QQ).terms():
  word='*'.join(str(a)+('^'+str(e)if e>1 else'')for a,e in zip(allvars,mon)if e);out.append(str(co)+('*'+word if word else''))
 return '+'.join(out).replace('+-','-')or'0'
def run(char):
 name='field_'+str(char);target=folder/(name+'_linear.txt');target.unlink(missing_ok=True);script='ring r=('+str(char)+',v1,v6),('+','.join(map(str,odd))+'),dp;ideal J='+','.join(fmt(p)for p in polys)+';ideal K='+','.join(fmt(p)for p in hom)+';module S=syz(K);matrix M=S;ideal L=0;for(int j=1;j<=ncols(M);j++){int good=1;for(int k=1;k<=nrows(M);k++){if(deg(M[k,j])>1){good=0;}}if(good==1){poly f=0;for(int k=1;k<=nrows(M);k++){f=f+M[k,j]*J[k];}if(deg(f)>1){ERROR("Expectedlinear");}if(f!=0){L=L,f;}}}L=std(L);print("LINEARS");print(L);write("'+str(target.resolve())+'",string(L));print("RELATIVE_SYZYGY_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=60,preexec_fn=limit);out=r.stdout+'\nSTDERR\n'+r.stderr;ok=r.returncode==0 and'RELATIVE_SYZYGY_DONE'in r.stdout and not r.stderr.strip()and not any(q.lstrip().startswith('?')for q in r.stdout.splitlines());print(name,'PASS'if ok else'FAIL',round(time.monotonic()-start,2),out[:2000],flush=True)
 except subprocess.TimeoutExpired:out='TIMEOUT';print(name,out,flush=True)
 (folder/(name+'.stdout')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,char)for char in(0,1009)]):f.result()
