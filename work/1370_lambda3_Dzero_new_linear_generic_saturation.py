import sys,json,sympy as s,subprocess,time,os
from pathlib import Path
v=s.symbols('v:15');r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');xx=s.symbols('x:12');lx=dict(zip(map(str,xx),xx));lv=dict(zip(map(str,v),v));old=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());su={v[0]:1,v[1]:r,v[6]:t,v[2]:b,v[3]:p,v[4]:2*c+A,v[5]:c,v[7]:-b,v[8]:2*h+C,v[9]:k,v[10]:h,v[13]:-(A-C)/4-(r-t)*b/2};image={x:s.expand(s.sympify(q,locals=lv).subs(su,simultaneous=True))for x,q in zip(xx,old['new_coordinates'])};Q=[s.expand(s.sympify(q,locals=lx).subs(image,simultaneous=True))for q in rec['Schur_constraints']+rec['reduced_Q5']];P=s.expand(s.sympify(old['Pfaffian_numerator'],locals=lx).subs(image,simultaneous=True));variables=[A,C,b,p,c,h,k];characteristic=sys.argv[1]if len(sys.argv)>1 else '469762049';name='work/1370_lambda3_Dzero_new_linear_generic_'+characteristic
# Rational coefficients are emitted as coefficient prefixes; no power/exponent division.
def emit(q):
 pp=s.Poly(q,r,t,*variables);terms=[]
 for mon,co in pp.terms():
  term='('+str(co)+')'
  for x,e in zip([r,t]+variables,mon):
   if e:term+='*'+str(x)+('^'+str(e)if e!=1 else '')
  terms.append(term)
 return '+'.join(terms)or '0'
items=[emit(q)for q in Q if q]+['z*('+emit(P)+')*A*C-1'];script='ring R=('+characteristic+',r,s),(A,C,b,p,c,h,k,z),dp;ideal J='+','.join(items)+';timer=1;ideal G=slimgb(J);print("GENERIC_NEW_LINEAR_GB");ncols(G);G;quit;';Path(name+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(name+'.out').write_text(rr.stdout);Path(name+'.err').write_text(rr.stderr);print('SATURATION_FINISHED',rr.returncode,'SECONDS',time.monotonic()-start,'TAIL',rr.stdout[-1500:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.out').write_bytes(ex.stdout or b'');Path(name+'.err').write_bytes(ex.stderr or b'');print('SATURATION_TIMEOUT90_NO_CONCLUSION',flush=True)
Path(name+'_data.json').write_text(json.dumps({'scope':'Newexactlinearnecessarycondition;GF(r,s)discoveryonlyunlesscharacteristic0andstrictreplayed','constraints':list(map(str,Q)),'Pnum':str(P)},indent=2)+'\n')
