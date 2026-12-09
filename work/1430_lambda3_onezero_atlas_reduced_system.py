import sys,json,sympy as s,time,os,subprocess
from pathlib import Path
from sympy.polys.rings import ring
v=s.symbols('v:15');r,l=s.symbols('r ell');lv=dict(zip(map(str,v),v));lv.update({'r':r,'ell':l});data=json.loads(Path('work/1418_lambda3_onezero_rank4_data.json').read_text());cases=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'];name=sys.argv[1];case=next(q for q in cases if q['case']==name);K=s.QQ.frac_field(r,l)if name=='finite_generic'else s.QQ.frac_field(r);free=[lv[q]for q in case['free']];R,*rv=ring(free,K);odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];S,*_=ring(odd,K);sol={lv[k]:s.sympify(text,locals=lv)for k,text in case['solutions'].items()};images=[R.from_expr(sol.get(q,q))for q in odd]
def sub(text):
 out=R.zero
 for mon,co in S.from_expr(s.sympify(text,locals=lv)).terms():
  term=R(co)
  for im,e in zip(images,mon):
   if e:term*=im**e
  out+=term
 return out
start=time.monotonic();Q=list(map(sub,data['constraints']));P=sub(data['PfSS']);print('ONEZERO_ATLAS_REDUCED',name,'QNONZERO',sum(bool(q)for q in Q),'PTerms',len(P),'SECONDS',time.monotonic()-start,flush=True);folder='work/1430_lambda3_onezero_'+name;Path(folder+'_data.json').write_text(json.dumps({'scope':'ExactQQfieldrankonecrossatlas;finite_genericdenominatorr*(ell-r),plus/inftydenr;F=r-1nonzero','free':case['free'],'constraints':list(map(str,Q)),'P':str(P)},indent=2)+'\n')
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=K.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(case['free'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or '0'
field='(0,r,ell)'if name=='finite_generic'else'(0,r)';script='ring T='+field+',('+','.join(case['free']+['z'])+'),dp;ideal J='+','.join([emit(q)for q in Q if q]+['z*('+emit(P)+')-1'])+';ideal G=slimgb(J);print("ONEZERO_ATLAS_GB");ncols(G);short=0;G;quit;';Path(folder+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD')
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',folder+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(folder+'.out').write_text(rr.stdout);Path(folder+'.err').write_text(rr.stderr);print('ONEZERO_ATLAS_CAS',name,rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1500],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(folder+'.out').write_bytes(ex.stdout or b'');Path(folder+'.err').write_bytes(ex.stderr or b'');print('ONEZERO_ATLAS_TIMEOUT',name,flush=True)
