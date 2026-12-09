import sys,json,time,os,subprocess,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
r,l,u=s.symbols('r ell u');base=s.QQ.frac_field(r,l);F=s.QQ.frac_field(u);data=json.loads(Path('work/1430_lambda3_onezero_finite_generic_data.json').read_text());free=s.symbols(' '.join(data['free']));S,*_=ring(list(free),base);R,*_=ring(list(free),F);loc={str(q):q for q in[r,l]+list(free)};name=sys.argv[1];images={'line':(u,-s.Integer(1)),'conic1':(2*u/(1+u*u),-2*u*u/(1+u*u)),'conic2':(-(1+u*u)/(2*u),-(1+u*u)/2)};rimg,limg=[F.from_sympy(q)for q in images[name]];start=time.monotonic();cache={}
def convert(co):
 key=str(co)
 if key in cache:return cache[key]
 def poly(p):
  ans=F.zero
  for (a,b),c in p.terms():ans+=F.convert(c,s.QQ)*rimg**a*limg**b
  return ans
 ans=poly(co.numer)/poly(co.denom);cache[key]=ans;return ans
def sub(text):return R.from_dict({m:convert(c)for m,c in S.from_expr(s.sympify(text,locals=loc)).terms()})
Q=[sub(q)for q in data['constraints']];P=sub(data['P']);folder='work/1455_lambda3_onezero_curve_'+name;Path(folder+'_data.json').write_text(json.dumps({'scope':'ExactQQ(u)ononecomponentofloweliminant;specialuvaluesnotyetcovered','r':str(images[name][0]),'ell':str(images[name][1]),'free':data['free'],'constraints':list(map(str,Q)),'P':str(P)},indent=2)+'\n');print('ONEZERO_CURVE_INPUT',name,'NQ',sum(bool(q)for q in Q),'Pterms',len(P),'SECONDS',time.monotonic()-start,flush=True)
def emit(q):
 out=[]
 for mon,co in q.terms():
  num,den=F.to_sympy(co).as_numer_denom();term='(number('+str(num).replace('**','^')+')/number('+str(den).replace('**','^')+'))'
  for var,e in zip(data['free'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  out.append(term)
 return '+'.join(out)or'0'
script='ring T=(0,u),('+','.join(data['free']+['z'])+'),dp;short=0;ideal J='+','.join([emit(q)for q in Q if q]+['z*('+emit(P)+')-1'])+';ideal G=slimgb(J);G=interred(G);print("CURVE_CANDIDATE_GB");dim(G);vdim(G);ncols(G);G;quit;';Path(folder+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD')
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',folder+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(folder+'.out').write_text(rr.stdout);Path(folder+'.err').write_text(rr.stderr);print('ONEZERO_CURVE_RESULT',name,rr.returncode,'SECONDS',time.monotonic()-start,'HEAD',rr.stdout[:1800],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(folder+'.out').write_bytes(ex.stdout or b'');Path(folder+'.err').write_bytes(ex.stderr or b'');print('ONEZERO_CURVE_TIMEOUT',name,flush=True)
