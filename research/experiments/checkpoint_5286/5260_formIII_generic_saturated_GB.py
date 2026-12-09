exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split("print('SETUP'")[0])
import subprocess,os,resource,math
base=Path('work/5260_formIII_generic_sat_'+str(parameter).replace('/','_'))
ss=[p for ix,p in nn['sources']if ix[:6]==tuple(range(6))]+[P];assert len(ss)==16
texts=[]
for p in ss:
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));t=str(p*den);assert '/'not in t and '('not in t;texts.append(t)
base.with_suffix('.in').write_text(','.join(ctx.names())+'\n65537\n'+',\n'.join(texts)+'\n')
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-t','1','-l','2','-v','2','-S'],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit)
 base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('SATURATED_FORMIII_GF_DISCOVERY_EXIT',r.returncode,time.monotonic()-st,'bytes',base.with_suffix('.out').stat().st_size if base.with_suffix('.out').exists()else None,flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('SATURATED_FORMIII_GF_TIMEOUT45',time.monotonic()-st,flush=True)
