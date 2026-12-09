from pathlib import Path
import subprocess,os,time,json
root=Path.cwd();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for name in ['minus_ninth','minus25','minus9','minus_quarter','minus_one']:
 for chart in ['zero','one']:
  p=Path('work/4292_'+name+'_'+chart+'.sing');st=time.monotonic()
  with p.with_suffix('.txt').open('w')as f:
   try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=40);code=r.returncode
   except subprocess.TimeoutExpired:code=124
  lines=p.with_suffix('.txt').read_text().splitlines();report={'name':name,'chart':chart,'returncode':code,'seconds':time.monotonic()-st,'markers':[l for l in lines if l.startswith('MU3_')]};reports.append(report);Path('work/4292_special_values_runtime.json').write_text(json.dumps(reports,indent=2)+'\n');print(report,flush=True)
