from pathlib import Path
import subprocess,os,resource,json
rows=[];env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
for mb in[1024,2048]:
 def limit():resource.setrlimit(resource.RLIMIT_AS,(mb*1024**2,mb*1024**2))
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f','work/5136_control_plain.in','-o','work/5139_control_'+str(mb)+'.out','-g','2','-e','1','-v','2'],env=env,capture_output=True,text=True,timeout=10,preexec_fn=limit);row={'limit_MB':mb,'exit':r.returncode,'stdout':r.stdout[-150:],'stderr':r.stderr[-150:]};print(row,flush=True);rows.append(row)
Path('work/5139_msolve_address_limit_positive_controls.json').write_text(json.dumps(rows,indent=2)+'\n')
