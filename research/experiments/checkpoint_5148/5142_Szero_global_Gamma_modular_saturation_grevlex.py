from pathlib import Path
import sympy as S,json,itertools,functools,time,subprocess,os,resource
st=time.monotonic();base=Path('work/5142_Szero_Gamma_satP_grevlex_2GiB');base.with_suffix('.in').write_text(Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text());print('REUSING32_EXPANDED_INPUT_CHECKED',flush=True)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu');cmd=['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-t','1','-v','2','-g','2','-l','2','-S']
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(rr.stdout);base.with_suffix('.stderr').write_text(rr.stderr);print('MODULAR_SATURATION_EXIT',rr.returncode,time.monotonic()-st,rr.stdout[-1500:],rr.stderr[-800:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('MODULAR_SATURATION_TIMEOUT_45S',time.monotonic()-st,flush=True)
