from pathlib import Path
import sys,os,subprocess,resource,time,json
name=sys.argv[1];char=int(sys.argv[2]);source=Path('work/904_finite3_'+name+'_0.sing').read_text();source=source.split(',h*(')[0].replace('ring r=0,','ring r='+str(char)+',').replace(',h),dp;', '),dp;')+';\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("work/923_'+name+'_'+str(char)+'_basis.txt",string(G));print("HOMOGENEOUS_COMPLETED");quit;\n';path=Path('work/923_'+name+'_'+str(char)+'.sing');path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/923_'+name+'_'+str(char)+'.log').open('w')as f:
 try:rc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55).returncode
 except subprocess.TimeoutExpired:rc=124
report={'returncode':rc,'seconds':time.monotonic()-start,'characteristic':char,'scope':'Homogeneous Pfaffian ideal only;no saturation or classification conclusion'};Path('work/923_'+name+'_'+str(char)+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
