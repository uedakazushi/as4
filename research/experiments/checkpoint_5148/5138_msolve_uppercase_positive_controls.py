from pathlib import Path
import subprocess,os,json
rows=[];env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
for name,vars,polys in [('upper','A,B','A*B-1,B^2-2'),('lower','aa,bb','aa*bb-1,bb^2-2')]:
 p=Path('work/5138_'+name);p.with_suffix('.in').write_text(vars+'\n65537\n'+polys+'\n');r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(p.with_suffix('.in')),'-o',str(p.with_suffix('.out')),'-g','2','-e','1'],env=env,capture_output=True,text=True,timeout=10);rows.append({'name':name,'exit':r.returncode,'stdout':r.stdout[-200:],'stderr':r.stderr[-200:]});print(rows[-1],flush=True)
Path('work/5138_msolve_uppercase_positive_controls.json').write_text(json.dumps(rows,indent=2)+'\n')
