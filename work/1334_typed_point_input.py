import json,sympy as s,os,subprocess,time
from pathlib import Path
from functools import lru_cache
n=s.Symbol('n');K=s.QQ_I.frac_field(n);ii=K.from_sympy(s.I);data=json.loads(Path('work/1329_lambda3_additive_curve_model_report.json').read_text());R=[[K.from_sympy(s.sympify(c,locals={'n':n}))for c in row]for row in data['R']]
def conjugate(p):return p.ring.from_dict({m:s.QQ_I.dtype(c.x,-c.y)for m,c in p.terms()})
@lru_cache(None)
def fmt(c):
 bar=K.field.new(conjugate(c.numer),conjugate(c.denom));real=(c+bar)/2;imag=(c-bar)/(2*ii)
 def expr(a):
  num,den=s.factor(K.to_sympy(a)).as_numer_denom();return 'number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+')'
 return '('+expr(real)+')+ii*('+expr(imag)+')'
entries=[]
for j in range(6):
 for k in range(4):entries.append('a*('+fmt(R[k][j])+')+b*('+fmt(R[4+k][j])+')+('+fmt(R[12+k][j])+')')
folder=Path('work/1334_lambda3_generic_c0_points');folder.mkdir(exist_ok=True);target=folder/'basis.txt';target.unlink(missing_ok=True);script='ring rr=(0,n),(a,b,ii),dp;option(redSB);option(redTail);matrix M[6][4]='+','.join(entries)+';ideal Q=minor(M,4);ideal I=ii^2+1;Q=reduce(Q,I);ideal J=Q,ii^2+1;ideal G=slimgb(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("GENERIC_C0_POINT_DONE");quit;';path=folder/'input.sing';path.write_text(script);print('INPUT_READY',len(script),flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';start=time.monotonic()
try:
 result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=90);print('RETURN',result.returncode,'SECONDS',time.monotonic()-start,result.stdout,result.stderr,flush=True);assert result.returncode==0 and'GENERIC_C0_POINT_DONE'in result.stdout and not result.stderr.strip()and not any(a.lstrip().startswith('?')for a in result.stdout.splitlines())
except subprocess.TimeoutExpired as exc:print('TIMEOUT',str(exc.stdout)[-3000:],flush=True)
