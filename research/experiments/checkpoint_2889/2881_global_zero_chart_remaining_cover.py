from pathlib import Path
import json,time,sys,itertools,sympy as s,subprocess,os
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);H=list(s.symbols('h0:7'));d=json.loads(Path('work/2861_adapted_zero_chart_kernel.json').read_text());N0=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);keep=[0,2,5,6,8,9,10];B=s.zeros(11,7)
for k,j in enumerate(keep):B[j,k]=1
B[3,1]=1;B[3,2]=2;N=(N0*B).applyfunc(s.cancel);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';results=[]
for fixed,label in [(0,'L0'),(1,'L2'),(2,'L5'),(3,'L6')]:
 vars=[h for k,h in enumerate(H)if k!=fixed]+[xi,eta];values=s.Matrix([s.Integer(1)if k==fixed else h for k,h in enumerate(H)]);ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)),ordering='lex');C=[[ctx.constant(0)for k in range(12)]for i in range(12)]
 for co,(i,j)in zip(N*values,PAIRS):
  pp=s.Poly(s.cancel(eta*co),*vars,domain=s.QQ);co=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][j]=co;C[j][i]=-co
 @lru_cache(None)
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
 P=pf(tuple(range(6)));generators=[];seen=set();ee=ctx.gens()[-1]
 for ix in itertools.combinations(range(12),8):
  poly=pf(ix)
  if not poly:continue
  power=int(min(m[-1]for m in poly.to_dict()));poly=poly//ee**power;poly=poly/poly.leading_coefficient();key=str(poly)
  if key in seen:continue
  seen.add(key);generators.append(poly)
 def ser(poly):return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in poly.to_dict().items())or'0'
 source='ring R=0,(a,t,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(map(ser,generators))+',a*('+ser(P)+')-1,t*eta-1;ideal G=slimgb(J);print("EXACT_REMAINING_DEFECT_CAS_READY");print(ncols(G));if(ncols(G)==1 && G[1]==1){print("EXACT_REMAINING_DEFECT_NONZERO_IMPOSSIBLE");}print(G);quit;\n';path=Path('work/2881_'+label+'.sing');path.write_text(source);print('GLOBAL_REMAINING_DEFECT_SOURCE_READY',label,len(generators),path.stat().st_size,time.monotonic()-start,flush=True)
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=60);unit=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'EXACT_REMAINING_DEFECT_NONZERO_IMPOSSIBLE'in rr.stdout.splitlines();record={'label':label,'unit':unit,'source':source,'output':rr.stdout,'stderr':rr.stderr,'seconds':time.monotonic()-start};print('GLOBAL_REMAINING_DEFECT_RESULT',label,unit,rr.stdout[-2800:],time.monotonic()-start,flush=True)
 except subprocess.TimeoutExpired as exc:record={'label':label,'unit':False,'status':'TIMEOUT_NO_RESULT','source':source,'partial_stdout':str(exc.stdout),'seconds':time.monotonic()-start};print('GLOBAL_REMAINING_DEFECT_TIMEOUT',label,time.monotonic()-start,flush=True)
 results.append(record);Path('work/2881_global_zero_chart_remaining_cover.json').write_text(json.dumps({'status':'EXACT_QQ_ALL_REMAINING_DEFECT_NONZERO_CHARTS'if all(c['unit']for c in results)and len(results)==4 else'INCOMPLETE_OR_NOT_ALL_UNIT','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n')
