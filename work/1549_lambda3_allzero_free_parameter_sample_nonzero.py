import json,sympy as s,os,subprocess,time
from pathlib import Path
rec=json.loads(Path('work/1540_lambda3_allzero_grassmann_rank_data.json').read_text());b0,b1,b2,y0,y1,y3=s.symbols('b0 b1 b2 y0 y1 y3');sub={b2:1,y1:2,y3:3};free=[b0,b1,y0];items=[]
for text in rec['odd_rank3']:
 pp=s.Poly(s.expand(s.sympify(text).subs(sub,simultaneous=True)),*free,domain=s.QQ)
 if pp:
  den,pp=pp.clear_denoms();items.append(str(pp.as_expr()).replace('**','^'))
facs=[s.expand(q.subs(sub,simultaneous=True))for q,e in s.factor_list(s.sympify(rec['P']))[1]]
for q in[facs[1]-1]:
 den,pp=s.Poly(q,*free,domain=s.QQ).clear_denoms();items.append(str(pp.as_expr()).replace('**','^'))
den,pp=s.Poly(facs[0],*free,domain=s.QQ).clear_denoms();items.append('zz*('+str(pp.as_expr()).replace('**','^')+')-'+str(den));base='work/1549_lambda3_allzero_free_parameter_sample_nonzero';script='ring T=0,(b0,b1,y0,zz),lp;short=0;option(redSB);option(redTail);ideal J='+','.join(items)+';ideal G=std(J);print("ALLZERO_FREE_PARAMETER_SAMPLE");dim(G);vdim(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic();rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=60);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());print('ALLZERO_FREE_PARAMETER_SAMPLE_DONE','SECONDS',time.monotonic()-start,rr.stdout[:3000],flush=True)
