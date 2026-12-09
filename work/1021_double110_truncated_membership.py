import sys,os,resource,subprocess,time;sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'double3_lambda110');v=D['variables'];P=D['pfaffian'];target=P*v[1]*(v[4]-2*v[5]);fmt=lambda pp:str(pp).replace('**','^');script='ring r=0,('+','.join(map(str,v))+'),dp;\nideal J='+','.join(map(fmt,D['generators']))+';\ndegBound=5;ideal G=std(J);degBound=0;poly T='+fmt(target)+';poly R=reduce(T,G);print("G_COLS");ncols(G);print("TARGET_ZERO");if(R==0){print(1);}else{print(0);}print("REMAINDER");R;print("TRUNCATED_COMPLETED");quit;\n';path=Path('work/1021_double110_truncated_membership.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,preexec_fn=limit,capture_output=True,text=True,timeout=55);print(r.stdout);print('STDERR',r.stderr,'RC',r.returncode)
except subprocess.TimeoutExpired:print('TIMEOUT')
