from pathlib import Path
import sympy as S,subprocess,os,resource,time,json
st=time.monotonic();src=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines();lines='\n'.join(src[2:]).split(',');last=lines[-1].strip();P=S.sympify(last.replace('^','**'));z=S.Symbol('z');sat=S.Poly(z*P-1,*S.symbols('z A B C D f j p x y'),domain=S.QQ);den,sat=sat.clear_denoms();text=S.sstr(sat.as_expr()).replace('**','^');assert'('not in text and'/'not in text
base=Path('work/5140_Szero_Gamma_aux_satP_elim_2GiB');base.with_suffix('.in').write_text('z,'+src[0]+'\n65537\n'+',\n'.join([q.strip()for q in lines[:-1]]+[text])+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-e','8','-t','1','-l','2','-v','2'],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('AUX_SAT_ELIM_EXIT',r.returncode,time.monotonic()-st,r.stdout[-1500:],r.stderr[-1000:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('AUX_SAT_ELIM_TIMEOUT45',time.monotonic()-st,flush=True)
