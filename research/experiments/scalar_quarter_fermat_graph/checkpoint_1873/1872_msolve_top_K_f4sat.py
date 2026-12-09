import sys,json,os,time,subprocess,resource,hashlib
from pathlib import Path
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx
from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
src=Path('work/1860_top_K_open.sing').read_text();names=src.split('ring r=0,(')[1].split('),dp;')[0].split(',');polys=src.split('ideal I=',1)[1].split(';',1)[0].split(',');dictionaries=[parse_expanded_integer_polynomial(p,names) for p in polys];assert names[-3:]==['u','h','t'];new_names=names[:-3];ctx=fmpq_mpoly_ctx.get(tuple(new_names),ordering='lex');equations=[]
for dd in dictionaries[:-3]:
 assert all(mon[-3:]==(0,0,0) for mon in dd);equations.append(ctx.from_dict({mon[:-3]:co for mon,co in dd.items()}))
P=ctx.from_dict({mon[:-3]:co for mon,co in dictionaries[-2].items() if mon[-2]==1});v=ctx.gens();sat=P*v[0]*v[-3]*v[-2]*v[-1];equations.append(sat);metadata=write_native_msolve_input('work/1872_top_K_f4sat.in',new_names,equations,469762049);print('F4SAT_SAFE_INPUT',metadata,'bytes',Path('work/1872_top_K_f4sat.in').stat().st_size,flush=True);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');started=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
with open('work/1872_top_K_f4sat.stdout','w') as out,open('work/1872_top_K_f4sat.stderr','w') as err:
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f','work/1872_top_K_f4sat.in','-o','work/1872_top_K_f4sat.out','-t','1','-v','2','-g','2','-l','2','-c','0','-S'],env=env,stdout=out,stderr=err,timeout=180,preexec_fn=limit);result={'returncode':rr.returncode}
 except subprocess.TimeoutExpired:result={'timeout_seconds':180}
record={'input_metadata':metadata,'result':result,'seconds':time.monotonic()-started,'scope':'Finite field discovery only. F4sat first15 borderPf saturated by xyz*v1*P,not an equationforcingthisproductzero;no QQ proof.'};Path('work/1872_top_K_f4sat.json').write_text(json.dumps(record,indent=2)+'\n');print('F4SAT_RESULT',record,flush=True)
if Path('work/1872_top_K_f4sat.out').exists():print(Path('work/1872_top_K_f4sat.out').read_text()[-2000:],flush=True)
