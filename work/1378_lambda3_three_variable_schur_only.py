import json,sys,time,sympy as s,os,subprocess
from pathlib import Path
from sympy.polys.rings import ring
r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');lv={str(q):q for q in(r,t,A,C,b,p,c,h,k)};K=s.QQ.frac_field(r,t);R,aa,cc,bb=ring([A,C,b],K);S,*sv=ring([A,C,b,p,c,h,k],K);rec=json.loads(Path('work/1374_lambda3_four_linear_elimination_report.json').read_text());solutions={lv[name]:s.sympify(q,locals=lv)for name,q in rec['solutions'].items()};images=[R.from_expr(solutions.get(q,q))for q in[A,C,b,p,c,h,k]];data=json.loads(Path('work/1370_lambda3_Dzero_new_linear_generic_469762049_data.json').read_text());start=time.monotonic()
def sub(q):
 out=R.zero
 for mon,co in S.from_expr(s.sympify(q,locals=lv)).terms():
  term=R(co)
  for im,e in zip(images,mon):
   if e:term*=im**e
  out+=term
 return out
Q=[]
for j,q in enumerate(data['constraints'][:12]):
 pp=sub(q);Q.append(pp);print('THREE_VARIABLE_J',j,'TERMS',len(pp),'SECONDS',time.monotonic()-start,flush=True)
P=R.one;print('SCHUR_ONLY_AC_SATURATION_NO_P_HYPOTHESIS',flush=True);Path('work/1378_lambda3_three_variable_reduction_data.json').write_text(json.dumps({'scope':'QQ(r,s)exactnecessaryequationsafterfourlinearconditions;lowpivotboundaryopen','variables':['A','C','b'],'constraints':list(map(str,Q)),'Pnum':str(P),'images':list(map(str,images))},indent=2)+'\n')
# Exact coefficient-prefix serialization, including number() casts on both sides.
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(['A','C','b'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or '0'
characteristic=sys.argv[1]if len(sys.argv)>1 else '469762049';name='work/1378_lambda3_three_variable_AC_P_'+characteristic;script='ring R=('+characteristic+',r,s),(A,C,b,z),dp;ideal J='+','.join([emit(q)for q in Q if q]+['z*('+emit(P)+')*A*C-1'])+';ideal G=slimgb(J);print("THREE_VARIABLE_AC_P_GB");ncols(G);G;quit;';Path(name+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD')
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(name+'.out').write_text(rr.stdout);Path(name+'.err').write_text(rr.stderr);print('THREE_VARIABLE_CAS_DONE',rr.returncode,rr.stdout[-1000:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.out').write_bytes(ex.stdout or b'');Path(name+'.err').write_bytes(ex.stderr or b'');print('THREE_VARIABLE_CAS_TIMEOUT_NO_CONCLUSION',flush=True)
