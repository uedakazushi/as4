import json,sympy as s,sys,os,subprocess,time,resource
from pathlib import Path
case=sys.argv[1];rec=json.loads(Path('work/1528_lambda3_allzero_odd_rankthree_data.json').read_text());v=s.symbols('v:15');loc=dict(zip(map(str,v),v));sub={v[2]:1}if case=='v2one'else{v[2]:0,v[3]:0,v[4]:1,v[5]:s.Rational(1,2),v[7]:0,v[9]:0,v[10]:v[8]/2};polys=[s.Poly(s.expand(s.sympify(text,locals=loc).subs(sub,simultaneous=True)),*[v[j]for j in(2,3,4,5,7,8,9,10,13)if v[j]not in sub],domain=s.QQ)for text in rec['Q']];free=list(polys[0].gens);P=s.Poly(s.expand(s.sympify(rec['P'],locals=loc).subs(sub,simultaneous=True)),*free,domain=s.QQ);items=[]
for p in polys:
 if not p:continue
 den,p=p.clear_denoms();items.append(str(p.as_expr()).replace('**','^'))
den,p=P.clear_denoms();items.append('z*('+str(p.as_expr()).replace('**','^')+')-'+str(den));names=list(map(str,free))+['z'];base='work/1532_lambda3_allzero_odd_'+case;Path(base+'.sing').write_text('ring T=0,('+','.join(names)+'),dp;short=0;ideal J='+','.join(items)+';option(redSB);option(redTail);ideal G=std(J);print("ALLZERO_NORMALIZED_GB");dim(G);ncols(G);G;quit;');Path(base+'.in').write_text(','.join(names)+'\n0\n'+',\n'.join(items)+'\n');env=dict(os.environ);start=time.monotonic()
if case=='sharedzero':env.update(LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');cmd=['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing']
else:env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';cmd=['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0']
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('ALLZERO_NORMALIZED_FINISHED',case,rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[:1600]if case=='sharedzero'else rr.stdout[-1200:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('ALLZERO_NORMALIZED_TIMEOUT',case,flush=True)
