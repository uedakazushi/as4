import sys,json,os,subprocess,re;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_flag_a_eps1');v=D['symbols'];h=s.Symbol('h');S=D['matrix'][:6,:6];Q=s.zeros(6)
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6);targets=D['matrix'][6:,:6]*Q[:,5];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[];folder=Path('work/1031_double_flag_a1_square_guidance');folder.mkdir(exist_ok=True)
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
for tag in('1018_double_flag_a1_gauges','1020_double_flag_a1_more_gauges','1025_double_flag_a1_v6zero','1027_double_flag_a1_torus','1032_double_flag_a1_last_chart'):
 src=Path('work')/tag;manifest=json.loads((src/'manifest.json').read_text())
 for case in manifest['reports']:
  if case['status']!='PROPER':continue
  ts=targets
  for jj,co in case['substitutions'].items():ts=ts.subs(v[int(jj)],s.sympify(co,locals={str(x):x for x in v})).applyfunc(s.expand)
  G=(src/('double3_flag_a_eps1_'+case['case']+'_basis.txt')).read_text().strip();name=tag[:4]+'_'+case['case'];path=folder/(name+'.sing');script='ring r=0,('+','.join(map(str,v))+',h),dp;ideal G=std(ideal('+G+'));ideal T='+','.join(fmt(pp)for pp in ts)+';ideal R=reduce(T,G);print("COUNT");size(R);print("DONE");quit;\n';path.write_text(script)
  try:
   rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=20);assert rr.returncode==0 and 'DONE'in rr.stdout and not rr.stderr.strip()and not any(x.lstrip().startswith('?')for x in rr.stdout.splitlines());count=int(re.search(r'COUNT\s+(\d+)',rr.stdout).group(1));print(name,'NONZERO',count,flush=True);reports.append({'case':name,'nonzero':count})
  except Exception as e:print(name,'ERROR',str(e)[:100],flush=True)
(folder/'report.json').write_text(json.dumps(reports,indent=2)+'\n')
