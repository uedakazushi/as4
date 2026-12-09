import json,sympy as s,os,subprocess,time
from pathlib import Path
from functools import lru_cache
q,t=s.symbols('q s');K=s.QQ_I.frac_field(q,t);ii=K.from_sympy(s.I);data=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=[[K.from_sympy(s.sympify(c,locals={'q':q,'s':t}))for c in row]for row in data['R']]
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
folder=Path('work/1335_lambda3_generic_c0_points');folder.mkdir(exist_ok=True);target=folder/'basis.txt';target.unlink(missing_ok=True);script='ring rr=(0,q,s),(a,b,ii),dp;option(redSB);option(redTail);matrix M[6][4]='+','.join(entries)+';ideal Q=minor(M,4);ideal I=ii^2+1;Q=reduce(Q,I);ideal J=Q,ii^2+1;ideal G=slimgb(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("GENERIC_C0_POINT_DONE");quit;';path=folder/'input.sing';path.write_text(script);print('INPUT_READY',len(script),flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';start=time.monotonic()
