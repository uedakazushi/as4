from pathlib import Path
import os,subprocess,time,json
cases={'unexpanded':'x*(x+1)-2','expanded':'x^2+x-2','sat_unexpanded':'z*(x+1)-1,\nx-1','sat_expanded':'z*x+z-1,\nx-1'};env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');results=[]
for case,polys in cases.items():
 names='z,x'if case.startswith('sat')else'x';base='work/1552_msolve_'+case;Path(base+'.in').write_text(names+'\n0\n'+polys+'\n');rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','0','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=20);out=Path(base+'.out').read_text()if Path(base+'.out').exists()else'';print('PAREN_CONTROL',case,'RC',rr.returncode,out[:1200],rr.stderr[:400],flush=True);results.append({'case':case,'input':polys,'returncode':rr.returncode,'output':out,'stderr':rr.stderr})
Path('work/1552_msolve_parenthesis_positive_control_report.json').write_text(json.dumps(results,indent=2)+'\n')
