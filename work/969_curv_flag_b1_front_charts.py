import sys,json,time,os,resource,subprocess
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'curv3_flag_b_eps1');R=D['ring'];v=D['variables'];name=sys.argv[1];cases={'v0one':{0:1},'v1one':{0:0,1:1},'v5one':{0:0,1:0,5:1},'Lone':{0:0,1:0,5:0,8:1-v[2]/2-v[4]}};su=cases[name]
def sub(pp):
 for j,co in su.items():pp=pp.compose(v[j],co if hasattr(co,'ring')else R(co))
 return pp
polys={}
for pp in D['generators']:
 q=sub(pp)
 if q:q=q.monic();polys[tuple(q.terms())]=q
pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];source='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in polys.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/969_'+name+'_basis.txt",string(G));print("FRONT_COMPLETED");quit;\n';p=Path('work/969_'+name+'.sing');p.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/969_'+name+'.log').open('w')as f:
 try:rc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55).returncode
 except subprocess.TimeoutExpired:rc=124
report={'returncode':rc,'seconds':time.monotonic()-start,'scope':'Curv flagb1 orderednonzero Kabfront charts;exploratory only'};Path('work/969_'+name+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
