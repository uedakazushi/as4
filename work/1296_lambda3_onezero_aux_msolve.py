import os,subprocess,time
from pathlib import Path
folder=Path('work/1296_lambda3_onezero_aux');folder.mkdir(exist_ok=True);lines=Path('work/1287_lambda3_lowzero_reduced/onezero.in').read_text().splitlines();pp=''.join(lines[2:]).split(',');sat=pp.pop();path=folder/'input.in';path.write_text(lines[0]+',h\n1009\n'+',\n'.join(pp+['h*('+sat+')-1'])+'\n');target=folder/'output.txt';target.unlink(missing_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';start=time.monotonic()
try:
 r=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=90);out=r.stdout+'\nSTDERR\n'+r.stderr;print('RETURN',r.returncode,'SECONDS',time.monotonic()-start,'BYTES',target.stat().st_size if target.exists()else 0,out[-1500:],flush=True)
except subprocess.TimeoutExpired as exc:out=str(exc.stdout)[-4000:]+'\nTIMEOUT';print('TIMEOUT',flush=True)
(folder/'log.txt').write_text(out)
