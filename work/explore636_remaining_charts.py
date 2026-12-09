import sympy as s,json,os,time,subprocess,resource
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
from sympy.polys.rings import ring
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);weights=[tuple(w)for w in D['weights']];repeated=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];perms=list(permutations(range(4)));seen=set();charts=[]
for support in combinations(repeated,4):
 if support in seen:continue
 orbit={tuple(sorted(weights.index(tuple(weights[j][pp[k]]for k in range(4)))for j in support))for pp in perms};seen|=orbit
 if s.Matrix.hstack(*[s.Matrix(weights[j])for j in support]).det()!=0:charts.append(support)
assert len(charts)==20
charts=charts[8:];pure=[4,5,8,10,11,14];env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(item):
 case,normal=item;inds=pure+[j for j in repeated if j not in normal];symbols=s.symbols(' '.join('z'+str(j)for j in inds));R,*gens=ring(list(symbols),s.QQ);z=[s.Integer(0)]*18
 for j,v in zip(inds,symbols):z[j]=v
 for j in normal:z[j]=s.Integer(1)
 C=[[R.zero for j in range(12)]for i in range(12)]
 for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a][b]=R.from_expr(v);C[b][a]=-C[a][b]
 @lru_cache(None)
 def pf(ix):
  if not ix:return R.one
  return sum(((-1)**(k+1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),R.zero)
 def fmt(poly):
  return'+'.join(str(co)+''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(symbols,mon)if n)for mon,co in poly.terms()).replace('+-','-')or'0'
 qs=[fmt(pf(ix).monic())for ix in combinations(range(12),8)if pf(ix)];p=pf(tuple(range(6)));qs+=['h*('+fmt(p)+')-1','g*'+'*'.join('z'+str(j)for j in repeated if j not in normal)+'-1'];script='ring r=0,('+','.join(map(str,symbols))+',h,g),dp;\nideal J='+','.join(qs)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nif(size(G)==1 && G[1]==1){print("EXACT_UNIT_PASS");}\nprint("COMPLETED");quit;\n';path=Path('work/636_'+str(case)+'.sing');path.write_text(script)
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 tm=time.monotonic()
 with Path('work/636_'+str(case)+'.log').open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=15);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 out=Path('work/636_'+str(case)+'.log').read_text();rec={'case':case,'normalization':normal,'seconds':round(time.monotonic()-tm,3),'exit_code':rc,'unit':'EXACT_UNIT_PASS'in out,'completed':'COMPLETED'in out};print(rec,flush=True);pf.cache_clear();return rec
with ThreadPoolExecutor(max_workers=2)as ex:reports=list(ex.map(run,enumerate(charts,start=8)))
Path('work/636_chart_report.json').write_text(json.dumps(reports,indent=2)+'\n')
