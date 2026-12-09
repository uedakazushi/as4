import sys,os,resource,subprocess,time,json
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
name=sys.argv[1];D=build_model(True,name);path=Path('work/958_'+name+'.sing');source='ring r=0,('+','.join(map(str,D['variables']))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/958_'+name+'_basis.txt",string(G));print("SIMPLE_CONTAINING_COMPLETED");quit;\n';path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/958_'+name+'.log').open('w')as f:
 try:rc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55).returncode
 except subprocess.TimeoutExpired:rc=124
report={'returncode':rc,'seconds':time.monotonic()-start,'characteristic':0,'scope':'Exploratory full saturated Pfaffian ideal,not a formal conclusion'};Path('work/958_'+name+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
