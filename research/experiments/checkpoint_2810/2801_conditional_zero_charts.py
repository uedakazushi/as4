from pathlib import Path
import subprocess,os,time
source=Path('work/2714_conditional_x1_y1_u11one.sing').read_text();assert 'v11-1'in source;source=source.replace('CONDITIONAL_X1_Y1_U11_ONE_DONE','CONDITIONAL_ZERO_CHART_DONE');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
for fix in ['v10-1','v10']:
 text=source.replace('v11-1','v11,'+fix);tag='nonzero'if fix=='v10-1'else'zero';path=Path('work/2801_conditional_u11zero_u10'+tag+'.sing');path.write_text(text);start=time.monotonic()
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],capture_output=True,text=True,env=env,timeout=30);Path('work/2801_conditional_u11zero_u10'+tag+'_raw.txt').write_text(rr.stdout+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines()),rr.stdout[-2000:];print('CONDITIONAL_ZERO_CHART',tag,time.monotonic()-start,rr.stdout[-5000:],flush=True)
 except subprocess.TimeoutExpired as exc:Path('work/2801_conditional_u11zero_u10'+tag+'_raw.txt').write_bytes((exc.stdout or b'')+(exc.stderr or b''));print('CONDITIONAL_ZERO_CHART_TIMEOUT',tag,flush=True)
