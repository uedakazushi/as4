import json,sys,sympy as s,os,subprocess,time
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor,as_completed
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];loc={str(x):x for x in v};even=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text());Q=[s.sympify(p,locals=loc)for p in even['quadratic_polynomials']];high=[v[j]for j in(11,12,14)];L=s.Matrix([[s.diff(p,x)for x in high]for p in Q]);sol=(L.inv()*s.Matrix([-p.subs(dict.fromkeys(high,0))for p in Q])).applyfunc(s.factor);r=s.Symbol('r');oddidx=[2,3,4,5,7,8,9,10,13];folder=Path('work/1287_lambda3_lowzero_reduced');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(name):
 su={v[0]:0,v[1]:0 if name=='twozero'else 1,v[6]:1 if name=='twozero'else r};F=1 if name=='twozero'else r-1;xx=[v[j]for j in oddidx]+([]if name=='twozero'else[r]);R,*rv=ring(xx,s.QQ);value={v[j]:R.from_expr(2*F*v[j])for j in oddidx};value.update({q:R.from_expr(s.sympify(co)*2*F)for q,co in su.items()});value.update({q:R.from_expr(s.cancel(p.subs(su)*2*F))for q,p in zip(high,sol)});C=[]
 for row in D['matrix'].tolist():
  out=[]
  for p in row:
   old=D['ring'].from_expr(p);answer=R.zero
   for mon,c in old.terms():
    assert sum(mon)==1;answer+=R(c)*value[v[mon.index(1)]]
   out.append(answer)
  C.append(out)
 @lru_cache(None)
 def pf(ids):
  if not ids:return R.one
  return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
 pp=[pf(tuple(range(6))+(a,b))for a,b in combinations(range(6,12),2)];P=pf(tuple(range(6)));sat=P if name=='twozero'else P*rv[-1]*(rv[-1]-1);pp.append(sat);path=folder/(name+'.in');path.write_text(','.join(map(str,xx))+'\n1000000007\n'+',\n'.join(str(p).replace('**','^')for p in pp)+'\n');print('REDUCED_INPUT',name,'NVAR',len(xx),'TERMS',list(map(len,pp)),flush=True);target=folder/(name+'.out');target.unlink(missing_ok=True);start=time.monotonic()
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0','-S'],env=env,capture_output=True,text=True,timeout=70);out=rr.stdout+'\nSTDERR\n'+rr.stderr;print(name,'RETURN',rr.returncode,'SECONDS',round(time.monotonic()-start,2),'BYTES',target.stat().st_size if target.exists()else 0,out[-800:],flush=True)
 except subprocess.TimeoutExpired as exc:out=str(exc.stdout)[-3000:]+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in('twozero','onezero')]):f.result()
