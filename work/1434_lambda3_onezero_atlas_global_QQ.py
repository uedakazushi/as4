import sys,json,time,sympy as s,os,subprocess,resource
from pathlib import Path
from sympy.polys.rings import ring
name=sys.argv[1];r,l=s.symbols('r ell');params=[r,l]if name=='finite_generic'else[r];K=s.QQ.frac_field(*params);data=json.loads(Path('work/1430_lambda3_onezero_'+name+'_data.json').read_text());vv=s.symbols(' '.join(data['free']));loc=dict(zip(map(str,params+list(vv)),params+list(vv)));R,*_=ring(list(vv),K);T,*_=ring(params+list(vv),s.QQ);start=time.monotonic();qraw=[R.from_expr(s.sympify(q,locals=loc))for q in data['constraints']];Praw=R.from_expr(s.sympify(data['P'],locals=loc));denominators=[]
def clear(q):
 den=next(iter(q.values())).denom.ring.one
 for co in q.values():den=den.lcm(co.denom)
 expr=den.as_expr();allowed=[r,r-1]+([l-r]if name=='finite_generic'else[])
 for f,e in s.factor_list(expr,*params)[1]:assert any(s.cancel(f/a).is_Rational for a in allowed),(name,'Unexpecteddenominator',f)
 denominators.append(str(expr));terms={}
 for oddmon,co in q.terms():
  num=co.numer*den.exquo(co.denom)
  for parmon,c in num.terms():terms[tuple(parmon)+tuple(oddmon)]=c
 return T.from_dict(terms)
Q=[clear(q)for q in qraw if q];P=clear(Praw);print('GLOBAL_ONEZERO_INPUT',name,'NQ',len(Q),'TERMS',sum(map(len,Q)),'SECONDS',time.monotonic()-start,flush=True)
def emit(q):
 out=[]
 for mon,co in q.terms():
  term='('+str(co)+')'
  for var,e in zip(list(map(str,params))+data['free'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or'0'
base='r*(r-1)'+('*(ell-r)'if name=='finite_generic'else'');script='ring R=0,('+','.join(list(map(str,params))+data['free']+['z'])+'),dp;ideal J='+','.join([emit(q)for q in Q]+['z*'+base+'*('+emit(P)+')-1'])+';ideal G=slimgb(J);print("GLOBAL_ONEZERO_ATLAS_GB");ncols(G);short=0;G;quit;';folder='work/1434_lambda3_onezero_global_'+name;Path(folder+'.sing').write_text(script);Path(folder+'_data.json').write_text(json.dumps({'scope':'WholeQQparameterbase,denominatorsprovedsafeonchart;notfield-only','denominators':denominators,'constraints':list(map(str,Q)),'Pnum':str(P),'localization':base},indent=2)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',folder+'.sing'],capture_output=True,text=True,env=env,timeout=90,preexec_fn=limit);Path(folder+'.out').write_text(rr.stdout);Path(folder+'.err').write_text(rr.stderr);print('GLOBAL_ONEZERO_CAS',name,rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1500],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(folder+'.out').write_bytes(ex.stdout or b'');Path(folder+'.err').write_bytes(ex.stderr or b'');print('GLOBAL_ONEZERO_TIMEOUT',name,flush=True)
