from pathlib import Path
import subprocess,os,resource,time,sys
mode=sys.argv[1];prime=int(sys.argv[2]);base=Path('work/5213_Sunit_full_even_lift_'+mode+'_'+str(prime));script=Path('work/5208_Sunit_full_even_module_'+mode+'_0.sing').read_text();script=script.replace('ring rr=0,','ring rr='+str(prime)+',');script=script.replace('if(ck==TARGET[row,1])','poly aim=0;if(row<=nrows(TARGET)){aim=TARGET[row,1];}if(ck==aim)');base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB');st=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('GF_FULL_EVEN_LIFT',mode,prime,r.returncode,time.monotonic()-st,r.stdout[:550],r.stderr[-200:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('GF_FULL_EVEN_LIFT_TIMEOUT45',mode,prime,time.monotonic()-st,flush=True)
