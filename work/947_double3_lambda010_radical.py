import sys,os,resource,subprocess,time,json
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda010');R=D['ring'];v=D['variables'];su={8:R.zero,11:4*v[1]}
def sub(pp):
 for j,co in su.items():pp=pp.compose(v[j],co)
 return pp
polys={}
for pp in D['generators']:
 q=sub(pp)
 if q:q=q.monic();polys[tuple(q.terms())]=q
pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in polys.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/947_double3_lambda010_radical_basis.txt",string(G));print("RADICAL_COMPLETED");quit;\n';path=Path('work/947_double3_lambda010_radical.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/947_double3_lambda010_radical.log').open('w')as f:
 try:rc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55).returncode
 except subprocess.TimeoutExpired:rc=124
report={'returncode':rc,'seconds':time.monotonic()-start,'scope':'Exploratory double010 after necessary radical v8=0,v11=4v1;global necessity still to certify.'};Path('work/947_double3_lambda010_radical_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
