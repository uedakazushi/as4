from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import subprocess,os,resource,time
folder=Path('work/1254_lambda3_msolve_highprime');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(name):
 text=Path('work/1248_lambda3_msolve/'+name+'.in').read_text();lines=text.splitlines();assert lines[1]=='1009';lines[1]='1000000007';path=folder/(name+'.in');path.write_text('\n'.join(lines)+'\n');target=folder/(name+'.out');target.unlink(missing_ok=True);start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',str(path),'-o',str(target),'-t','1','-v','2','-g','2','-l','2','-c','0','-S'],env=env,capture_output=True,text=True,timeout=180,preexec_fn=limit);out=rr.stdout+'\nSTDERR\n'+rr.stderr;print(name,'RETURN',rr.returncode,'SECONDS',round(time.monotonic()-start,2),'BYTES',target.stat().st_size if target.exists()else 0,out[-1300:],flush=True)
 except subprocess.TimeoutExpired as exc:out=(exc.stdout or b'').decode(errors='replace')+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,name)for name in('generic_sat','F0_sat')]):f.result()
