from pathlib import Path
import sys,time,json,subprocess,os,signal,resource
sys.path.insert(0,'code')
src=Path('work/2725_global_u11_linear_target.py').read_text();src=src[:src.index('maxdegree=int(')];exec(compile(src,'<original_global_C>','exec'),globals());print('GLOBAL_ORIGINAL_PF_SOURCE_READY',time.monotonic()-start,flush=True)
def y_one(poly):
 dd={}
 for mon,co in poly.to_dict().items():
  mm=list(mon);mm[-1]=0;mm=tuple(mm);dd[mm]=dd.get(mm,0)+co
 return ctx.from_dict({m:c for m,c in dd.items()if c})
pfs=[y_one(p)for ix,p in nn['sources']if p];assert len(pfs)==495
P=y_one(P);target=y_one(target)
char=int(sys.argv[1])if len(sys.argv)>1 else 1009;source='ring R=('+str(char)+',x),('+','.join('v'+str(j)for j in range(12))+'),dp;option(redSB);\nideal J='+','.join(map(str,pfs))+';\npoly P='+str(P)+';poly TARGET='+str(target)+';ideal Q=quotient(J,ideal(P));print("ORIGINAL_COLON_READY");print(ncols(Q));ideal G=slimgb(Q);poly NF=reduce('+str(y_one(q))+',G);print("COLON_REDUCTION_CHECK");print(G);quit;\n';path=Path('work/2813_y1_colon_'+str(char)+'.sing');path.write_text(source);print('PARAMETRIC_Q9_SOURCE_WRITTEN',char,len(source),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env,start_new_session=True,preexec_fn=limit)
try:
 out,err=proc.communicate(timeout=120);Path('work/2813_y1_colon_'+str(char)+'_raw.txt').write_text(out+err);assert proc.returncode==0 and not any(l.lstrip().startswith('?')for l in out.splitlines()),(out[-2000:],err);print('PARAMETRIC_Q9_CASE_COMPLETED',char,time.monotonic()-start,out[-1000:],err,flush=True)
except subprocess.TimeoutExpired:
 os.killpg(proc.pid,signal.SIGKILL);out,err=proc.communicate();Path('work/2813_y1_colon_'+str(char)+'_raw.txt').write_text(out+err);print('PARAMETRIC_Q9_TIMEOUT_NO_MEMBERSHIP_RESULT',char,time.monotonic()-start,flush=True)
