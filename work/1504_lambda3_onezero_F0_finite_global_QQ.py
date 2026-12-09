import sys,json,os,subprocess,time,sympy as s,resource
from pathlib import Path
rec=json.loads(Path('work/1473_lambda3_onezero_F0_finite_generic_data.json').read_text());l,z,y=s.symbols('ell z yy');free=[s.Symbol(q)for q in rec['free']];loc={str(q):q for q in[l,z,y]+free};items=[];denoms=[]
for text in rec['constraints']+['z*('+rec['P']+')-1']:
 q=s.cancel(s.sympify(text,locals=loc));num,den=q.as_numer_denom();denoms.append(den);items.append(num)
base=l*l-1
for den in denoms:
 if den.free_symbols:base=s.lcm(base,den)
items.append(y*base-1);names=[y,z]+free+[l];pp=[]
for q in items:
 if not q:continue
 poly=s.Poly(q,*names,domain=s.QQ);_,poly=poly.clear_denoms();pp.append(str(poly.as_expr()).replace('**','^'))
basepath='work/1504_lambda3_onezero_F0_finite_global_QQ';Path(basepath+'.in').write_text(','.join(map(str,names))+'\n0\n'+',\n'.join(pp)+'\n');Path(basepath+'.sing').write_text('ring T=0,('+','.join(map(str,names))+'),dp;short=0;ideal J='+','.join(pp)+';ideal G=slimgb(J);print("F0_GLOBAL_QQ_GB");dim(G);ncols(G);G;quit;');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',basepath+'.in','-o',basepath+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(basepath+'.stdout').write_text(rr.stdout);Path(basepath+'.stderr').write_text(rr.stderr);print('F0_GLOBAL_QQ_FINISHED',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1600:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(basepath+'.stdout').write_bytes(ex.stdout or b'');Path(basepath+'.stderr').write_bytes(ex.stderr or b'');print('F0_GLOBAL_QQ_TIMEOUT',flush=True)
