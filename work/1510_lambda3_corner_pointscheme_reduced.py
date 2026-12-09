from pathlib import Path
import os,subprocess,time
base='work/1510_lambda3_corner_generic_pointscheme_reduced';src=Path('work/1507_lambda3_corner_generic_pointscheme.sing').read_text();src=src.replace('short=0;','short=0;option(redSB);option(redTail);');Path(base+'.sing').write_text(src);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],env=env,capture_output=True,text=True,timeout=180);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines())and'CORNER_GENERIC_POINTSCHEME'in rr.stdout;print('CORNER_GENERIC_REDUCED_PASS','SECONDS',time.monotonic()-start,'BYTES',len(rr.stdout),rr.stdout[:150],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('CORNER_GENERIC_REDUCED_TIMEOUT',flush=True)
