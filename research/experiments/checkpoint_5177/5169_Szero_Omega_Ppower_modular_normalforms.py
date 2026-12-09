from pathlib import Path
import os,subprocess,resource,time,json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();lines=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines();names=lines[0].split(',');ctx=fmpq_mpoly_ctx.get(tuple(names));polys='\n'.join(lines[2:]).split(',');PP=fmpq_mpoly(polys[-1].strip(),ctx);x,y=ctx.gens()[-2:];rem=(x*y-17)*(x*y-33);sources=[p.strip()for p in polys[:-1]];env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu');reports=[]
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
for exponent in range(1,6):
 target=rem*PP;base=Path('work/5169_Omega_Ppower_'+str(exponent));base.with_suffix('.in').write_text(lines[0]+'\n65537\n'+',\n'.join(sources+[str(target)])+'\n')
 try:r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-t','1','-l','2','-v','2','-n','1'],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit)
 except subprocess.TimeoutExpired as ex:print('OMEGA_PPOWER_NF_TIMEOUT35',exponent,time.monotonic()-st,flush=True);break
 base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);assert r.returncode==0,(exponent,r.returncode,r.stderr[-200:]);text=base.with_suffix('.out').read_text();text=text[text.index('[')+1:text.rindex(']')].strip();rem=fmpq_mpoly(text,ctx);row={'exponent':exponent,'remainder_terms':len(rem.to_dict()),'zero':not rem,'seconds':time.monotonic()-st};reports.append(row);print(row,flush=True)
 if not rem:break
Path('work/5169_Szero_Omega_Ppower_modular_normalforms.json').write_text(json.dumps({'status':'MODULAR_DISCOVERY_ONLY','reports':reports},indent=2)+'\n')
