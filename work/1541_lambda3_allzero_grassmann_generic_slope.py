import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
rec=json.loads(Path('work/1540_lambda3_allzero_grassmann_rank_data.json').read_text());b0,b1,b2,y0,y1,y3=s.symbols('b0 b1 b2 y0 y1 y3');free=[b0,b1,y0,y1,y3];polys=[s.Poly(s.sympify(text),b0,b1,b2,y0,y1,y3,domain=s.QQ)for text in rec['odd_rank3']];items=[]
for pp in polys:
 if pp:
  den,pp=pp.clear_denoms();items.append(str(pp.as_expr()).replace('**','^'))
factors=s.factor_list(s.sympify(rec['P']))[1];assert len(factors)==2
for var,(fac,e)in zip(('zz','ww'),factors):
 assert e==1;poly=s.Poly(fac,b0,b1,b2,y0,y1,y3,domain=s.QQ);den,pp=poly.clear_denoms();items.append(var+'*('+str(pp.as_expr()).replace('**','^')+')-'+str(den))
base='work/1541_lambda3_allzero_grassmann_generic_slope';script='ring T=(0,b2),('+','.join(map(str,free))+',zz,ww),dp;short=0;ideal J='+','.join(items)+';ideal G=slimgb(J);print("ALLZERO_GRASS_GENERIC_SLOPE");dim(G);ncols(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=90);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());print('GRASS_GENERIC_SLOPE_DONE','SECONDS',time.monotonic()-start,rr.stdout[:1200],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('GRASS_GENERIC_SLOPE_TIMEOUT',flush=True)
