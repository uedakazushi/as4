import sys,sympy as s,json,os,subprocess
from pathlib import Path
sys.path.insert(0,'code')
from exact_msolve_input import write_msolve_input
x,z=s.symbols('x z');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');records=[]
for name,vars,eqs,ch in[('quadratic',[x],[x*(x+1)-2],0),('saturation',[z,x],[z*(x+1)-1,x-1],0),('finite_fraction',[z,x],[x/2-1,x-2,z],1009)]:
 base='work/1561_adapter_'+name;meta=write_msolve_input(base+'.in',vars,eqs,ch);rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=20);out=Path(base+'.out').read_text();assert rr.returncode==0;print('EXACT_ADAPTER_CONTROL',name,out,flush=True);records.append({'case':name,'metadata':meta,'output':out,'returncode':rr.returncode})
gftext=records[2]['output'];gfpolys=s.sympify(gftext[gftext.index('['):].split(']:')[0]+']',locals={'x':x,'z':z});gfpolys=[s.Poly(q,z,x,modulus=1009).monic().as_expr()for q in gfpolys];assert set(gfpolys)=={x-2,z};assert'x^2+x-2'in records[0]['output']and'2*z-1'in records[1]['output'];Path('work/1561_msolve_exact_adapter_control_report.json').write_text(json.dumps(records,indent=2)+'\n')

print("EXACT_MSOLVE_ADAPTER_CONTROLS_PASS",flush=True)
