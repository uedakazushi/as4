import sys,os,subprocess,signal,time,resource,itertools
from pathlib import Path
sys.path.insert(0,'code')
src=Path('work/2725_global_u11_linear_target.py').read_text();src=src[:src.index('maxdegree=int(')];exec(compile(src,'<original_global_kernel>','exec'),globals())
def normalize(p):
 dd={}
 for mon,co in p.to_dict().items():
  if mon[11]:continue
  mm=list(mon);mm[10]=0;mm=tuple(mm);dd[mm]=dd.get(mm,0)+co
 return ctx.from_dict({mon:co for mon,co in dd.items()if co})
P0=normalize(P);pfs=[normalize(nn['pfaffian'](tuple(range(6))+pair))for pair in itertools.combinations(range(6,12),2)];char=int(sys.argv[1])if len(sys.argv)>1 else 1009
source='ring R=('+str(char)+',x,y),(h,'+','.join('v'+str(j)for j in range(10))+'),dp;option(redSB);\nideal J='+','.join(map(str,pfs))+',h*('+str(P0)+')-1;ideal G=slimgb(J);print("ORIGINAL_GENERIC_ZERO_CHART_DONE");print(ncols(G));print(dim(G));print(G);ideal A=reduce(J,G);int j;for(j=1;j<=ncols(A);j++){if(A[j]!=0){ERROR("Original inclusion failed");}}print("ORIGINAL_INPUT_REDUCTION_PASS");quit;\n';path=Path('work/2809_generic_original_zero_'+str(char)+'.sing');path.write_text(source);print('ORIGINAL_GENERIC_ZERO_SOURCE_READY',char,len(source),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True,preexec_fn=limit)
try:
 out,err=proc.communicate(timeout=120);Path('work/2809_generic_original_zero_'+str(char)+'_raw.txt').write_text(out+err);assert proc.returncode==0 and'ORIGINAL_INPUT_REDUCTION_PASS'in out and not any(l.lstrip().startswith('?')for l in out.splitlines()),(out[-2000:],err);print('ORIGINAL_GENERIC_ZERO_COMPLETED',char,time.monotonic()-start,out[-1200:],flush=True)
except subprocess.TimeoutExpired:
 os.killpg(proc.pid,signal.SIGKILL);out,err=proc.communicate();Path('work/2809_generic_original_zero_'+str(char)+'_raw.txt').write_text(out+err);print('ORIGINAL_GENERIC_ZERO_TIMEOUT_NO_CLASSIFICATION',char,time.monotonic()-start,flush=True)
