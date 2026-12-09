"""Replay all saved Singular certificates after repairing size-vs-ncols loops."""
import os,re,resource,subprocess,time,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path.cwd();OUT=ROOT/'work/941_singular_column_audit';OUT.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
paths=sorted((ROOT/'certificates').rglob('*.sing'));reports=[]
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def run(path):
 relative=path.relative_to(ROOT/'certificates');source=path.read_text();fixed=re.sub(r'<=size\((REDT|RED|ORIGINAL|ORIG)\)',r'<=ncols(\1)',source);target=OUT/relative;target.parent.mkdir(parents=True,exist_ok=True);target.write_text(fixed);markers=re.findall(r'print\("([^"\n]*PASS[^"\n]*)"\)',fixed);start=time.monotonic()
 try:
  result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(target)],capture_output=True,text=True,env=env,preexec_fn=limit,timeout=65);stdout=result.stdout;stderr=result.stderr;returncode=result.returncode
 except subprocess.TimeoutExpired as e:
  stdout=(e.stdout or b'').decode(errors='replace')if isinstance(e.stdout,bytes)else(e.stdout or'');stderr='TIMEOUT';returncode=124
 errors=[line for line in stdout.splitlines()if line.lstrip().startswith('?')];status='PASS'if returncode==0 and not stderr.strip()and not errors and markers and all(marker in stdout for marker in markers)else'FAIL'
 target.with_suffix('.stdout').write_text(stdout+'\nSTDERR\n'+stderr)
 report={'certificate':str(relative),'status':status,'seconds':round(time.monotonic()-start,2),'returncode':returncode,'changed':fixed!=source,'original_sha256':hashlib.sha256(source.encode()).hexdigest(),'fixed_sha256':hashlib.sha256(fixed.encode()).hexdigest(),'markers':markers,'errors':errors,'stderr':stderr[:400]};return report
with ThreadPoolExecutor(max_workers=4)as pool:
 for future in as_completed([pool.submit(run,path)for path in paths]):
  report=future.result();reports.append(report);print(report['status'],report['certificate'],report['seconds'],report['errors'],flush=True);(OUT/'manifest.json').write_text(json.dumps({'scope':'All saved Singular scripts with complete ideal-column membership loops;not a full mathematical audit.','total':len(paths),'completed':len(reports),'reports':reports},indent=2)+'\n')
print('COLUMN_AUDIT_FINISHED',len(reports),'PASS',sum(r['status']=='PASS'for r in reports),flush=True)
