from pathlib import Path
prefix=Path('work/3153_conditional_seven_planes_candidate.py').read_text().split("meta={'status':")[0]
exec(compile(prefix,'conditional7_parameter_polynomials','exec'))
cases=[('h1_xi_half',None,None),('h2_eta_line',(2*g[-2]-1)/3,ctx.constant(1)),('h3_eta_rational',-(2*g[-2]-1),g[-2]-5),('h4_eta_rational',g[-2]*(2*g[-2]-1),g[-2]+4),('h5_eta_rational',3*(3*g[-2]-4)*(g[-2]-1),5*g[-2]-4)]
results=[]
def curve(p,name,n,d):
 if name=='h1_xi_half':sp=list(g);sp[-2]=ctx.constant(fmpq(1,2));return p.compose(*sp)
 power=int(p.degrees()[-1]);groups={}
 for m,c in p.to_dict().items():
  ae=int(m[-1]);mm=m[:-1]+(0,);groups.setdefault(ae,{})[mm]=c
 return sum((ctx.from_dict(dd)*n**ae*d**(power-ae)for ae,dd in groups.items()),ctx.constant(0))
for name,n,d in cases:
 ps=[curve(p,name,n,d)for p in polys];ps=[p for p in ps if p];pp=curve(P,name,n,d);field='(0,eta)'if name=='h1_xi_half'else'(0,xi)';script=script_for(field,ps,pp,'POLE_CURVE_'+name);path=Path('work/3163_'+name+'.sing');path.write_text(script)
 try:
  run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=20);Path('work/3163_'+name+'.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines());info=[l for l in run.stdout.splitlines()if l.startswith(('GB_SIZE ','GB_DIM ','GB_VDIM '))];rec={'curve':name,'status':'QQ_PARAMETER_GB_COMPLETE','info':info,'VDIM2':'GB_VDIM 2'in info}
 except subprocess.TimeoutExpired as exc:
  Path('work/3163_'+name+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT20\n');rec={'curve':name,'status':'TIMEOUT20_NO_CONCLUSION'}
 results.append(rec);print('CONDITIONAL_POLE_CURVE_RESULT',rec,time.monotonic()-start,flush=True);Path('work/3163_conditional7_five_pole_curves.json').write_text(json.dumps({'status':'QQ_RATIONAL_POLE_CURVE_GENERIC_DIAGNOSTICS_NOT_ALL_CLOSED_PROOF','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
