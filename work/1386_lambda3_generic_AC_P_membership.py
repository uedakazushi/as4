import json,sympy as s,os,subprocess,time
from pathlib import Path
from sympy.polys.rings import ring
r,t,A,C,b=s.symbols('r s A C b');K=s.QQ.frac_field(r,t);R,*_=ring([A,C,b],K);loc={str(q):q for q in(r,t,A,C,b)};data=json.loads(Path('work/1377_lambda3_three_variable_reduction_data.json').read_text());Q=[R.from_expr(s.sympify(q,locals=loc))for q in data['constraints'][:12]];P=R.from_expr(s.sympify(data['Pnum'],locals=loc))
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(['A','C','b'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or '0'
script='ring R=(0,r,s),(A,C,b),dp;short=0;ideal J='+','.join(emit(q)for q in Q if q)+';poly TARGET=('+emit(P)+')*A*C;ideal G=slimgb(J);poly REM=reduce(TARGET,G);print("GENERIC_AC_P_REMAINDER_BEGIN");REM;print("GENERIC_AC_P_REMAINDER_END");if(REM==0){matrix LL=lift(J,ideal(TARGET));if(matrix(J)*LL!=matrix(ideal(TARGET))){ERROR("Identity");}print("GENERIC_AC_P_EXACT_LIFT_PASS");print("DENOMS_BEGIN");for(int j=1;j<=nrows(LL);j++){poly q=LL[j,1];while(q!=0){print(string(denominator(leadcoef(q))));q=q-lead(q);}}print("DENOMS_END");print("LIFT_BEGIN");LL;print("LIFT_END");}quit;';name='work/1386_lambda3_generic_AC_P_membership';Path(name+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],capture_output=True,text=True,env=env,timeout=120);Path(name+'.out').write_text(rr.stdout);Path(name+'.err').write_text(rr.stderr);print('GENERIC_AC_P_DONE',rr.returncode,'SECONDS',time.monotonic()-start,'BYTES',len(rr.stdout),'HEAD',rr.stdout[:250],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.out').write_bytes(ex.stdout or b'');Path(name+'.err').write_bytes(ex.stderr or b'');print('GENERIC_AC_P_TIMEOUT_NO_CERT',flush=True)
