from pathlib import Path
import os,subprocess,time,resource
base='work/1533_lambda3_allzero_v2_integer_GF';src=Path('work/1532_lambda3_allzero_odd_v2one.in').read_text();lines=src.splitlines();assert lines[1]=='0';lines[1]='1009';Path(base+'.in').write_text('\n'.join(lines)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('ALLZERO_V2_INTEGER_GF',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1500:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('ALLZERO_V2_GF_TIMEOUT',flush=True)
