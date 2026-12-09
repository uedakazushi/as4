from pathlib import Path
import json,sys,time,os,subprocess,resource
st=time.monotonic();prime=int(sys.argv[1]);d=json.load(open('work/5251_global_tzero_DHC_unit_0.json'));II=d['sources'][:15]+d['sources'][-2:];names=d['variables'];base=Path('work/5295_global_DHC_Qonly_'+str(prime));txt='ring r='+str(prime)+',('+','.join(names)+'),dp;\nshort=0;\nideal I='+',\n'.join(II)+';\nideal B=std(I);\nprint("QONLY_BASIS_SIZE "+string(size(B)));\nprint("QONLY_BASIS_DIM "+string(dim(B)));\nprint(B);\nquit;\n';base.with_suffix('.sing').write_text(txt)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('GLOBAL_DHC_QONLY_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:250],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('GLOBAL_DHC_QONLY_TIMEOUT35',prime,time.monotonic()-st,flush=True)
