from pathlib import Path
import os,subprocess,signal,time,json
start=time.monotonic();source=Path('work/2708_original_x1_y1_GF.sing').read_text().replace('ring r=1009,','ring r=0,');assert ',h*('in source;source=source.replace('-1;\nideal G=slimgb(J);','-1,v11-1,4*v9-4*v10+6*v11;\nideal G=modGB("slimgb",J,1);');assert'modGB("slimgb",J,1)'in source and'v11-1'in source
source='LIB "modstd.lib";\n'+source;path=Path('work/2783_original_u11one_modular.sing');path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['SINGULARPATH']='/workspace/as4-cas/root/usr/share/singular/LIB';proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','--threads=1','--flint-threads=1','-q',str(path)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env,start_new_session=True)
try:
 out,err=proc.communicate(timeout=180);Path('work/2783_original_u11one_modular_raw.txt').write_text(out+err);assert proc.returncode==0 and'ALL_ORIGINAL_FIBER_INPUTS_INCLUDED'in out and not any(l.lstrip().startswith('?')for l in out.splitlines())and not err.strip(),(out[-3000:],err);print('EXACT_MODULAR_ORIGINAL_U11_ONE_PASS',time.monotonic()-start,out[-3500:],flush=True)
except subprocess.TimeoutExpired:
 os.killpg(proc.pid,signal.SIGKILL);out,err=proc.communicate();Path('work/2783_original_u11one_modular_raw.txt').write_text(out+err);print('EXACT_MODULAR_TIMEOUT_NOT_A_RESULT',time.monotonic()-start,flush=True)
