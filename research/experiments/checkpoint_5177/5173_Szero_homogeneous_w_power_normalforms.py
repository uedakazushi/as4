exec(open('work/5150_Szero_quartic_coefficient_identity_span.py').read().split('for d in[2,4]:')[0])
import subprocess,os,resource
G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;sources=Q+Phi+[G];targets=[vs[7]**e*P*Omega for e in range(6)];texts=[]
for poly in sources+targets:
 den=S.ilcm(*[S.QQ.to_sympy(co).q for co in poly.values()]);ss=str(poly*den).replace('**','^');assert'('not in ss and'/'not in ss;texts.append(ss)
base=Path('work/5173_Szero_homogeneous_w_power_NF');base.with_suffix('.in').write_text('A,B,C,D,f,j,p,w,x,y\n65537\n'+',\n'.join(texts)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-t','1','-l','2','-v','2','-n','6'],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('HOMOGENEOUS_W_POWER_NF_EXIT',r.returncode,time.monotonic()-st,'output_bytes',base.with_suffix('.out').stat().st_size,flush=True)
 if r.returncode==0:
  txt=base.with_suffix('.out').read_text();parts=txt[txt.index('[')+1:txt.rindex(']')].split(',');assert len(parts)==6;report=[{'w_power':i,'zero':p.strip()=='0','length':len(p)}for i,p in enumerate(parts)];print(report,flush=True);Path('work/5173_Szero_homogeneous_w_power_normalforms.json').write_text(json.dumps({'status':'MODULAR_DISCOVERY_ONLY','normalforms':report},indent=2)+'\n')
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('HOMOGENEOUS_W_POWER_NF_TIMEOUT35',time.monotonic()-st,flush=True)
