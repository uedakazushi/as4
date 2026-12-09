from pathlib import Path
import json,os,subprocess,resource,time,sys
prime=int(sys.argv[1]);st=time.monotonic();d=json.load(open('work/5251_global_tzero_DHC_unit_0.json'));base=Path('work/5254_global_tzero_DHC_basis_'+str(prime));script='ring rr='+str(prime)+',('+','.join(d['variables'])+'),dp;\nshort=0;\nideal II='+',\n'.join(d['sources'])+';\nprint("GLOBAL_DHC_GF_BASIS_BEGIN");\nideal GG=std(II);\nprint("BASIS_SIZE "+string(size(GG)));\nfor(int k=1;k<=size(GG);k++){print("BASIS "+string(k)+" "+string(GG[k]));}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('GLOBAL_DHC_GF_BASIS_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:1800],r.stderr[-250:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('GLOBAL_DHC_GF_BASIS_TIMEOUT45',prime,time.monotonic()-st,flush=True)
