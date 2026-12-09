import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_grassmann import chart
D=build_model(False,'simple3_lambda3');data=chart(D,'odd');V=data['V'];b=s.symbols('b:5');y=s.symbols('y:5');allzero={y[2]:-4*b[3]+2*b[4],y[4]:-b[0]*b[4]+b[1]*b[3]+4*b[3]-2*b[4]};cases=[('allzero',allzero,1)]
for ind in(0,1,6):
 target=y[2]if ind==1 else y[4];value=s.solve(V[ind],target)[0];su={target:value};others=[j for j in(0,1,6)if j!=ind];cases.append(('onezero'+str(ind),su,V[others[0]].subs(su,simultaneous=True)))
folder=Path('work/1298_lambda3_F0_lowzero_reduced');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(job):
 name,su,nonzero=job;xx=list(b)+[q for q in y if q not in su];R,*rv=ring(xx,s.QQ);old=list(b)+list(y)+[s.Symbol('h')];vals=[R.from_expr(s.sympify(su.get(q,q)))if q!=old[-1]else R.zero for q in old]
 def sub(p):
  ans=R.zero
  for m,c in p.terms():
   term=R(c)
   for q,e in zip(vals,m):
    if e:term*=q**e
   ans+=term
  return ans
 pp=[sub(p)for p in data['bordered']];P=sub(data['P']);sat=P*R.from_expr(s.sympify(nonzero));print('F0_LOWZERO_REDUCED',name,'NVAR',len(xx),'P',str(P)[:500],'TERMS',list(map(len,pp)),flush=True);Path('work/1298_'+name+'_coordinates.json').write_text(json.dumps({'substitutions':{str(q):str(p)for q,p in su.items()},'V':[str(s.expand(q.subs(su,simultaneous=True)))for q in V],'P':str(P),'nonzero':str(nonzero)},indent=2)+'\n');path=folder/(name+'.in');path.write_text(','.join(map(str,xx))+',u\n1009\n'+',\n'.join([str(p).replace('**','^')for p in pp]+['u*('+str(sat).replace('**','^')+')-1'])+'\n');target=folder/(name+'.out');target.unlink(missing_ok=True);start=time.monotonic()
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=90);out=rr.stdout+'\nSTDERR\n'+rr.stderr;print(name,'RETURN',rr.returncode,'SECONDS',round(time.monotonic()-start,2),'BYTES',target.stat().st_size if target.exists()else 0,out[-700:],flush=True)
 except subprocess.TimeoutExpired as exc:out=str(exc.stdout)[-2000:]+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in cases]):f.result()
