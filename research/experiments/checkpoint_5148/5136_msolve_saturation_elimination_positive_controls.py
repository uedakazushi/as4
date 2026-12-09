from pathlib import Path
import subprocess,os,json,time
st=time.monotonic();env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu');rows=[]
for name,chars,extra in [('plain','a,b\n65537\na*b-1,\nb^2-2\n',[]),('sat','a,b\n65537\na*b-1,\nb^2-2,\na\n',['-S']),('elim','a,b\n65537\na*b-1,\nb^2-2\n',['-e','1']),('sat_elim','a,b\n65537\na*b-1,\nb^2-2,\na\n',['-S','-e','1'])]:
 p=Path('work/5136_control_'+name);p.with_suffix('.in').write_text(chars);r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(p.with_suffix('.in')),'-o',str(p.with_suffix('.out')),'-g','2','-t','1','-v','2']+extra,env=env,capture_output=True,text=True,timeout=10);row={'name':name,'exit':r.returncode,'out':p.with_suffix('.out').read_text()if p.with_suffix('.out').exists()else None,'stdout':r.stdout[-500:],'stderr':r.stderr[-500:]};print(row,flush=True);rows.append(row)
Path('work/5136_msolve_positive_controls.json').write_text(json.dumps({'cases':rows,'seconds':time.monotonic()-st},indent=2)+'\n')
