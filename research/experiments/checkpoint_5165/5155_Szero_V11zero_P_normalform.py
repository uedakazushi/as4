from pathlib import Path
import subprocess,os,resource,time
st=time.monotonic();base=Path('work/5155_Szero_V11zero_P_NF');base.with_suffix('.in').write_text(Path('work/5151_Szero_V11zero_Gamma_satP.in').read_text());env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-t','1','-l','2','-v','2','-n','1'],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('S0_W0_P_NORMALFORM_EXIT',r.returncode,time.monotonic()-st,r.stdout[-800:],r.stderr[-350:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('S0_W0_P_NORMALFORM_TIMEOUT45',time.monotonic()-st,flush=True)
