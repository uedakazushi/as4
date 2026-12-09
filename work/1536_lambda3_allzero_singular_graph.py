import sys,json,sympy as s,os,subprocess,time,resource
from pathlib import Path
mode=sys.argv[1];v=s.symbols('v:15');loc=dict(zip(map(str,v),v));rec=json.loads(Path('work/1535_lambda3_allzero_normal_determinants_report.json').read_text());dl=s.sympify(rec['detL'],locals=loc);dr=s.sympify(rec['detR'],locals=loc);norm=s.Poly(s.expand(dl*dr).subs(v[2],1),*[v[j]for j in(3,4,5,7,8,9,10,13)],domain=s.QQ);den,nn=norm.clear_denoms();source=Path('work/1532_lambda3_allzero_odd_v2one.in').read_text().splitlines();source[1]='1009'if mode=='GF'else'0';text='\n'.join(source).rstrip()+',\n'+str(nn.as_expr()).replace('**','^')+'\n';base='work/1536_lambda3_allzero_singular_graph_'+mode;Path(base+'.in').write_text(text);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('ALLZERO_SINGULAR_GRAPH',mode,rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1400:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('ALLZERO_SINGULAR_GRAPH_TIMEOUT',mode,flush=True)
