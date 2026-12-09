import sympy as s,json,sys,os,subprocess,time
from pathlib import Path
from itertools import permutations
from concurrent.futures import ThreadPoolExecutor
from sympy.polys.rings import ring
from flint import fmpq_mpoly_ctx,fmpq
v=s.symbols('v:15');loc=dict(zip(map(str,v),v));data=json.loads(Path('work/1300_lambda3_allzero_odd_block_decomposition_report.json').read_text());odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];R,*rv=ring(odd,s.QQ);B=[[R.from_expr(s.sympify(c,locals=loc))for c in row]for row in data['B']]
def det(M):
 n=len(M);ans=R.zero
 for p in permutations(range(n)):
  sg=(-1)**sum(p[j]>p[k]for j in range(n)for k in range(j+1,n));q=R(sg)
  for j,k in enumerate(p):q*=M[j][k]
  ans+=q
 return ans
N=[row[:3]for row in B[:3]];P=det(N);adj=[[(-1)**(j+k)*det([[N[a][b]for b in range(3)if b!=j]for a in range(3)if a!=k])for k in range(3)]for j in range(3)];Q=[]
for j in range(3):
 for k in range(3):Q.append(P*B[j+3][k+3]-sum((B[j+3][a]*adj[a][b]*B[b][k+3]for a in range(3)for b in range(3)),R.zero))
K=fmpq_mpoly_ctx.get(tuple(map(str,odd)));facts=[]
for j,q in enumerate(Q):
 fp=K.from_dict({m:fmpq(str(c))for m,c in q.terms()});co,fs=fp.factor();facts.append({'index':j,'coefficient':str(co),'factors':[[str(p),e]for p,e in fs]});print('CROSSRANK_FACTOR',j,str(facts[-1])[:700],flush=True)
Path('work/1304_lambda3_allzero_crossrank_report.json').write_text(json.dumps({'P':str(P),'constraints':list(map(str,Q)),'factors':facts,'scope':'NecessaryrankB<=3andPdetNnonzeroonly;highblockcompatibilitynotyetincluded.'},indent=2)+'\n');folder=Path('work/1304_lambda3_allzero_crossrank');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(sat):
 name='nativeSat'if sat else'aux';xx=list(map(str,odd))+([]if sat else['h']);pp=list(map(str,Q))+([str(P)]if sat else['h*('+str(P)+')-1']);path=folder/(name+'.in');path.write_text(','.join(xx)+'\n'+('1000000007'if sat else'1009')+'\n'+',\n'.join(p.replace('**','^')for p in pp)+'\n');target=folder/(name+'.out');target.unlink(missing_ok=True);start=time.monotonic()
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0']+(['-S']if sat else[]),env=env,capture_output=True,text=True,timeout=90);out=rr.stdout+'\nSTDERR\n'+rr.stderr;print('CROSSRANK_RESULT',name,rr.returncode,round(time.monotonic()-start,2),'BYTES',target.stat().st_size if target.exists()else 0,out[-800:],flush=True)
 except subprocess.TimeoutExpired as exc:out=str(exc.stdout)[-3000:]+'\nTIMEOUT';print('CROSSRANK_TIMEOUT',name,flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(run,(True,False)))
