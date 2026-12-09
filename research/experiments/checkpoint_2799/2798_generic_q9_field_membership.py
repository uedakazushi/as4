from pathlib import Path
import sys,time,json,subprocess,os,signal,resource
sys.path.insert(0,'code')
src=Path('work/2725_global_u11_linear_target.py').read_text();src=src[:src.index('maxdegree=int(')];exec(compile(src,'<original_global_C>','exec'),globals());print('GLOBAL_ORIGINAL_PF_SOURCE_READY',time.monotonic()-start,flush=True)
pfs=[p for ix,p in nn['sources']if p];assert len(pfs)==495
char=int(sys.argv[1])if len(sys.argv)>1 else 1009;source='ring R=('+str(char)+',x,y),('+','.join('v'+str(j)for j in range(12))+'),dp;\noption(redSB);degBound=5;\nideal J='+','.join(map(str,pfs))+';\npoly TARGET='+str(target)+';\nideal G=slimgb(J);print("PARAMETRIC_DEGREE5_BASIS");print(ncols(G));poly NF=reduce(TARGET,G);if(NF==0){print("PARAMETRIC_Q9_IDENTITY_MEMBERSHIP");}else{print("BOUNDED_PARAMETRIC_Q9_NONZERO_REMAINDER");print(size(NF));};quit;\n';path=Path('work/2798_parametric_q9_'+str(char)+'.sing');path.write_text(source);print('PARAMETRIC_Q9_SOURCE_WRITTEN',char,len(source),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env,start_new_session=True,preexec_fn=limit)
try:
 out,err=proc.communicate(timeout=120);Path('work/2798_parametric_q9_'+str(char)+'_raw.txt').write_text(out+err);assert proc.returncode==0 and not any(l.lstrip().startswith('?')for l in out.splitlines()),(out[-2000:],err);print('PARAMETRIC_Q9_CASE_COMPLETED',char,time.monotonic()-start,out[-1000:],err,flush=True)
except subprocess.TimeoutExpired:
 os.killpg(proc.pid,signal.SIGKILL);out,err=proc.communicate();Path('work/2798_parametric_q9_'+str(char)+'_raw.txt').write_text(out+err);print('PARAMETRIC_Q9_TIMEOUT_NO_MEMBERSHIP_RESULT',char,time.monotonic()-start,flush=True)
