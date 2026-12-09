from pathlib import Path
import subprocess,os,time,json
start=time.monotonic();src=Path('work/3003_generic_cubic_coefficient_module.sing').read_text().replace('(zz),dp;','(zz),(c,dp);');path=Path('work/3006_generic_cubic_module_c_order.sing');path.write_text(src);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());complete=valid and'CUBIC49_MODULE_ALL_DONE'in rr.stdout.splitlines();Path('work/3006_generic_cubic_module_c_order.stdout').write_text(rr.stdout);out={'status':'EXACT_GENERIC_CUBIC49_C_ORDER_MODULE_STD_LIFT_COMPLETE'if complete else'CAS_FAILURE_OR_INCOMPLETE','returncode':rr.returncode,'stdout_file':'work/3006_generic_cubic_module_c_order.stdout','stderr':rr.stderr,'seconds':time.monotonic()-start};print(out,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_MODULE_BASIS','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print(out,flush=True)
Path('work/3006_generic_cubic_module_c_order.json').write_text(json.dumps(out,indent=2)+'\n')
