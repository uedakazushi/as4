import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
from sympy.polys.rings import ring
name,order=sys.argv[1:3];u,z=s.symbols('u z');K=s.QQ.frac_field(u);data=json.loads(Path('work/1455_lambda3_onezero_curve_'+name+'_data.json').read_text());report=json.loads(Path('work/1456_lambda3_onezero_curve_'+name+'_hilbert_report.json').read_text());free=s.symbols(' '.join(data['free']));loc={str(q):q for q in[u,z]+list(free)};R,*_=ring(list(free)+[z],K);alpha=[s.sympify(report['odd_coordinates_over_scale'][str(q)],locals={'u':u})for q in free];Z2=s.sympify(report['scale_squared'],locals={'u':u});targets=[R.from_expr(q-a*z)for q,a in zip(free,alpha)]+[R.from_expr(z*z-Z2)]
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(list(free)+[z],mon):
   if e:term+='*'+str(var)+('^'+str(e)if e!=1 else'')
  out.append(term)
 return '+'.join(out)or'0'
src=Path('work/1455_lambda3_onezero_curve_'+name+'.sing').read_text();head=src[:src.index(';ideal G=slimgb(J);')];reorder=''
if order=='reverse':reorder='ideal JR;int k;for(k=1;k<=ncols(J);k++){JR[k]=J[ncols(J)+1-k];}J=JR;'
tail=';'+reorder+'ideal TARGET='+','.join(emit(q)for q in targets)+''';matrix LL=lift(J,TARGET);matrix ER=matrix(J)*LL-matrix(TARGET);int a,b;for(a=1;a<=nrows(ER);a++){for(b=1;b<=ncols(ER);b++){if(ER[a,b]!=0){ERROR("Scalaridentity");}}}short=0;print("CANONICAL_TARGET_LIFT_PASS");print("DENOMS_BEGIN");int i,j;poly pp;for(j=1;j<=ncols(LL);j++){for(i=1;i<=nrows(LL);i++){pp=LL[i,j];while(pp!=0){print(string(denominator(leadcoef(pp))));pp=pp-lead(pp);}}}print("DENOMS_END");print("LIFT_BEGIN");LL;print("LIFT_END");quit;''';base='work/1475_lambda3_'+name+'_'+order+'_canonical_lift';Path(base+'.sing').write_text(head+tail);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],capture_output=True,text=True,env=env,timeout=120);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);print('CANONICAL_LIFT_FINISHED',name,order,rr.returncode,'SECONDS',time.monotonic()-start,'BYTES',len(rr.stdout),'HEAD',rr.stdout[:140],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('CANONICAL_LIFT_TIMEOUT',name,order,flush=True)
