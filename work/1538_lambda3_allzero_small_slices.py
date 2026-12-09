import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
name=sys.argv[1];v=s.symbols('v:15');loc=dict(zip(map(str,v),v));rec=json.loads(Path('work/1528_lambda3_allzero_odd_rankthree_data.json').read_text());sub={v[2]:1,v[3]:0,v[7]:0,v[9]:0};
if name=='sparse':sub[v[4]]=0
free=[v[j]for j in(2,3,4,5,7,8,9,10,13)if v[j]not in sub];polys=[s.Poly(s.expand(s.sympify(text,locals=loc).subs(sub,simultaneous=True)),*free,domain=s.QQ)for text in rec['Q']];P=s.Poly(s.expand(s.sympify(rec['P'],locals=loc).subs(sub,simultaneous=True)),*free,domain=s.QQ);items=[]
for p in polys:
 if p:
  den,p=p.clear_denoms();items.append(str(p.as_expr()).replace('**','^'))
den,p=P.clear_denoms();items.append('z*('+str(p.as_expr()).replace('**','^')+')-'+str(den));base='work/1538_lambda3_allzero_'+name;script='ring T=0,('+','.join(map(str,free))+',z),dp;short=0;option(redSB);option(redTail);ideal J='+','.join(items)+';ideal G=std(J);print("ALLZERO_SLICE");dim(G);ncols(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=60);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(line.lstrip().startswith('?')for line in rr.stdout.splitlines());print('ALLZERO_SLICE_DONE',name,'SECONDS',time.monotonic()-start,rr.stdout[:2600],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('ALLZERO_SLICE_TIMEOUT',name,flush=True)
