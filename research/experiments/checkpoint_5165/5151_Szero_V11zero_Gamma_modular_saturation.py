exec(open('work/5150_Szero_quartic_coefficient_identity_span.py').read().split('for d in[2,4]:')[0])
import subprocess,os,resource
Pzero=R.from_dict({es:co for es,co in P.items()if not es[7]});Qzero=[R.from_dict({es:co for es,co in q.items()if not es[7]})for q in Q];Fzero=[R.from_dict({es:co for es,co in q.items()if not es[7]})for q in Phi]
G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;ps=Qzero+Fzero+[G,Pzero];texts=[]
for pol in ps:
 den=S.ilcm(*[S.QQ.to_sympy(co).q for co in pol.values()]);ss=str(den*pol).replace('**','^');assert'/'not in ss and'('not in ss;texts.append(ss)
base=Path('work/5151_Szero_V11zero_Gamma_satP');base.with_suffix('.in').write_text('A,B,C,D,f,j,p,x,y\n65537\n'+',\n'.join(texts)+'\n');env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-g','2','-t','1','-l','2','-v','2','-S'],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('S0_W0_SATURATION_EXIT',r.returncode,time.monotonic()-st,r.stdout[-700:],r.stderr[-350:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('S0_W0_SATURATION_TIMEOUT45',time.monotonic()-st,flush=True)
