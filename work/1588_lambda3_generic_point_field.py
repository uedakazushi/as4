import json,time,os,subprocess,resource,sympy as s
from pathlib import Path
from functools import lru_cache
q,t=s.symbols('q s');K=s.QQ_I.frac_field(q,t);prime=469762049;ii=int(s.sqrt_mod(prime-1,prime));rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=[[K.from_sympy(s.sympify(c,locals={'q':q,'s':t}))for c in row]for row in rec['R']]
def polynomial(pp):
 pieces=[]
 for mon,co in pp.terms():
  a,b=co.x,co.y;val=(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)+ii*int(b.numerator)*pow(int(b.denominator)%prime,-1,prime))%prime
  if not val:continue
  term='number('+str(val)+')'
  for var,e in zip((q,t),mon):
   if e:term+='*'+str(var)+('^'+str(e)if e!=1 else'')
  pieces.append(term)
 return '+'.join(pieces)or'number(0)'
@lru_cache(None)
def emit(co):return '(('+polynomial(co.numer)+')/('+polynomial(co.denom)+'))'
entries=['a*'+emit(R[k][j])+'+b*'+emit(R[4+k][j])+'+c*'+emit(R[8+k][j])+'+'+emit(R[12+k][j])for j in range(6)for k in range(4)]
script='ring T=('+str(prime)+',q,s),(a,b,c),dp;short=0;matrix M[6][4]='+','.join(entries)+';ideal J=minor(M,4);ideal G=slimgb(J);print("GENERIC_POINT_FIELD_PASS");dim(G);vdim(G);ncols(G);G;quit;';base='work/1588_lambda3_generic_point_field';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=90,preexec_fn=limit);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr.strip() and'GENERIC_POINT_FIELD_PASS'in rr.stdout and not any(a.lstrip().startswith('?')for a in rr.stdout.splitlines());print('GENERIC_POINT_FIELD_DISCOVERY',time.monotonic()-start,rr.stdout[:250],flush=True)
except subprocess.TimeoutExpired as e:
 Path(base+'.out').write_bytes(e.stdout or b'');Path(base+'.err').write_bytes(e.stderr or b'');print('GENERIC_POINT_FIELD_TIMEOUT',time.monotonic()-start,flush=True)
