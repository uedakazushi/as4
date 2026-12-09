from pathlib import Path
import os,subprocess,time,resource
src=Path('work/1528_lambda3_allzero_odd_rankthree.sing').read_text();names=src.split('ring T=0,(')[1].split('),dp;')[0];items=src.split('ideal J=',1)[1].split(';option',1)[0];base='work/1530_lambda3_allzero_odd_msolve';Path(base+'.in').write_text(names+'\n0\n'+items.replace(',',',\n')+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=120,preexec_fn=limit);Path(base+'.stdout').write_text(rr.stdout);Path(base+'.stderr').write_text(rr.stderr);print('ALLZERO_ODD_MSOLVE',rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1300:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.stdout').write_bytes(ex.stdout or b'');Path(base+'.stderr').write_bytes(ex.stderr or b'');print('ALLZERO_ODD_MSOLVE_TIMEOUT',flush=True)
