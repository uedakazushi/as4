import json,sympy as s,time,os,subprocess,resource
from pathlib import Path
rec=json.loads(Path('work/1540_lambda3_allzero_grassmann_rank_data.json').read_text());vs=s.symbols('b0 b1 b2 y0 y1 y3');items=[]
for text in rec['odd_rank3']:
 pp=s.Poly(s.sympify(text),*vs,domain=s.QQ)
 if pp:
  den,pp=pp.clear_denoms();items.append(str(pp.as_expr()).replace('**','^'))
for var,(fac,e)in zip(('zz','ww'),s.factor_list(s.sympify(rec['P']))[1]):
 assert e==1;den,pp=s.Poly(fac,*vs,domain=s.QQ).clear_denoms();items.append(var+'*('+str(pp.as_expr()).replace('**','^')+')-'+str(den))
base='work/1542_lambda3_allzero_grassmann_factored_global';names=['ww','zz','b0','b1','y0','y1','y3','b2'];Path(base+'.in').write_text(','.join(names)+'\n0\n'+',\n'.join(items)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('GRASS_GLOBAL_ODD_FINISHED',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1500:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('GRASS_GLOBAL_ODD_TIMEOUT',flush=True)
