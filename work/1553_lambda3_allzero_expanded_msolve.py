import sys,json,sympy as s,time,os,subprocess,resource
from pathlib import Path
name=sys.argv[1];source={'v2one':'work/1532_lambda3_allzero_odd_v2one.in','grassmann':'work/1542_lambda3_allzero_grassmann_factored_global.in'}[name];lines=Path(source).read_text().splitlines();names=lines[0].split(',');symbols=s.symbols(' '.join(names));loc=dict(zip(names,symbols));exprs=s.sympify('['+'\n'.join(lines[2:]).replace('^','**')+']',locals=loc);out=[]
for expr in exprs:
 pp=s.Poly(s.expand(expr),*symbols,domain=s.QQ);den,pp=pp.clear_denoms();text=s.sstr(pp.as_expr()).replace('**','^');assert'('not in text and')'not in text and'/'not in text;assert s.Poly(s.sympify(text.replace('^','**'),locals=loc),*symbols,domain=s.QQ)==pp;out.append(text)
base='work/1553_lambda3_allzero_'+name+'_expanded';Path(base+'.in').write_text(','.join(names)+'\n0\n'+',\n'.join(out)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic();print('FULL_EXPANDED_INTEGER_INPUT_PASS',name,'POLYS',len(out),flush=True)
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('EXPANDED_ALLZERO_MSOLVE_FINISHED',name,rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1300:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('EXPANDED_ALLZERO_MSOLVE_TIMEOUT',name,flush=True)
