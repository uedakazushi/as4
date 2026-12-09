import json,sympy as s,os,subprocess,time
from pathlib import Path
rec=json.loads(Path('work/1540_lambda3_allzero_grassmann_rank_data.json').read_text());b=s.symbols('b:5');y0,y1,y3=s.symbols('y0 y1 y3');sub={b[0]:0,b[1]:0,b[2]:0,y1:0};free=[y0,y3,b[3],b[4]];items=[]
for text in rec['bordered']:
 pp=s.Poly(s.expand(s.sympify(text).subs(sub,simultaneous=True)),*free,domain=s.QQ)
 if pp:
  den,pp=pp.clear_denoms();items.append(str(pp.as_expr()).replace('**','^'))
P=s.Poly(s.expand(s.sympify(rec['P']).subs(sub,simultaneous=True)),*free,domain=s.QQ);den,pp=P.clear_denoms();items.append('z*('+str(pp.as_expr()).replace('**','^')+')-'+str(den));base='work/1544_lambda3_allzero_full_small_slice';script='ring T=0,('+','.join(map(str,free))+',z),dp;short=0;option(redSB);option(redTail);ideal J='+','.join(items)+';ideal G=std(J);print("ALLZERO_FULL_SMALL_SLICE");dim(G);vdim(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic();rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=60);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());print('ALLZERO_FULL_SMALL_SLICE','SECONDS',time.monotonic()-start,rr.stdout,flush=True)
