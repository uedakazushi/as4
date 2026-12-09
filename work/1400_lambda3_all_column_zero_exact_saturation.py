import sys,json,sympy as s,subprocess,os,time
from pathlib import Path
r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');lv={str(q):q for q in(r,t,A,C,b,p,c,h,k)};data=json.loads(Path('work/1370_lambda3_Dzero_new_linear_generic_469762049_data.json').read_text());hs=c-(r-t)*b/2+1/b;js=-(r-t)*b/2;ks=hs+js+c;su={A:0,C:0,h:hs,k:ks};Q=[]
for q in data['constraints']:
 expr=s.cancel(s.sympify(q,locals=lv).subs(su,simultaneous=True));num,den=expr.as_numer_denom();assert not(den.free_symbols-{b});Q.append(s.Poly(num,r,t,b,p,c,domain=s.QQ))
P=s.cancel(s.sympify(data['Pnum'],locals=lv).subs(su,simultaneous=True)).as_numer_denom()[0];PP=s.Poly(P,r,t,b,p,c,domain=s.QQ)
def emit(q):
 terms=[]
 for mon,co in q.terms():
  term='('+str(co)+')'
  for var,e in zip(['r','s','b','p','c'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  terms.append(term)
 return '+'.join(terms)or '0'
characteristic=sys.argv[1]if len(sys.argv)>1 else '0';name='work/1400_lambda3_all_column_zero_'+characteristic;items=[emit(q)for q in Q if q]+['z*r*s*b*(1-r+s)*('+emit(PP)+')-1'];script='ring R='+characteristic+', (r,s,b,p,c,z),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);if(reduce(poly(1),G)!=0){print("PROPER_ALL_COLUMN_ZERO");ncols(G);G;}else{print("UNIT_ALL_COLUMN_ZERO");}quit;';Path(name+'.sing').write_text(script);Path(name+'_data.json').write_text(json.dumps({'scope':'Alllowopen,triplecolumnzero,newL/E,bnonzero,Fnonzeroapplied;notGFconclusion','constraints':list(map(lambda q:str(q.as_expr()),Q)),'Pnum':str(PP.as_expr())},indent=2)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(name+'.out').write_text(rr.stdout);Path(name+'.err').write_text(rr.stderr);print('ALL_COLUMN_ZERO_DONE',rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1000],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.out').write_bytes(ex.stdout or b'');Path(name+'.err').write_bytes(ex.stderr or b'');print('ALL_COLUMN_ZERO_TIMEOUT_NO_CONCLUSION',flush=True)
