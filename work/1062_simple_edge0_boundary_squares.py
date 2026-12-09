import sys,json,os,subprocess,re;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
folder=Path('work/1062_simple_edge0_boundary_squares');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';manifest=json.loads(Path('work/1060_simple_edge0_boundary/manifest.json').read_text())
for case in manifest['reports']:
 if case['status']!='PROPER':continue
 D=build_model(True,case['model']);v=D['symbols'];h=s.Symbol('h');S=D['matrix'][:6,:6];Q=s.zeros(6)
 for i in range(6):
  for j in range(i+1,6):
   a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
 targets=D['matrix'][6:,:6]*Q[:,5]
 for jj,co in case['substitutions'].items():targets=targets.subs(v[int(jj)],s.sympify(co,locals={str(x):x for x in v})).applyfunc(s.expand)
 def fmt(pp):
  terms=[]
  for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
   word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
  return '+'.join(terms).replace('+-','-')or'0'
 name=case['model']+'_'+case['case'];G=(Path('work/1060_simple_edge0_boundary')/(name+'_basis.txt')).read_text().strip();p=folder/(name+'.sing');p.write_text('ring r=0,('+','.join(map(str,v))+',h),dp;ideal G=std(ideal('+G+'));ideal T='+','.join(fmt(pp)for pp in targets)+';ideal R=reduce(T,G);print("NONZERO");size(R);write("'+str((folder/(name+'_remainders.txt')).resolve())+'",string(R));print("DONE");quit;\n');r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,capture_output=True,text=True,timeout=30);print(name,r.stdout,r.stderr,flush=True)
