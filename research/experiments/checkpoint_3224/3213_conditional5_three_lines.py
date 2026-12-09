from pathlib import Path
prefix=Path('work/3186_conditional_five_planes.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'native_five_plane_sources_only','exec'))
from flint import fmpq
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
cases=[('xi2',2),('xi14over13',fmpq(14,13)),('xi_equals_eta',None)];results=[]
for name,value in cases:
 sp=list(g)
 if value is None:sp[-1]=g[-2];parameter='xi';pointsub=list(g);pointsub[-2]=ctx.constant(3);pointsub[-1]=ctx.constant(3)
 else:sp[-2]=ctx.constant(value);parameter='eta';pointsub=list(g);pointsub[-2]=ctx.constant(value);pointsub[-1]=ctx.constant(3)
 ps=[p.compose(*sp)for p in polys];pp=P.compose(*sp)
 for label,field,budget in [('GFpoint','32003',15),('QQcurve','(0,'+parameter+')',30)]:
  pps=ps;PPP=pp
  if label=='GFpoint':pps=[p.compose(*pointsub)for p in polys];PPP=P.compose(*pointsub)
  script='ring R='+field+',(hh,v0,v2,v5,v6,v10,v9),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for p in pps if p)+',hh*('+ser(PPP)+')-1;print("LINE5_INPUT_READY");ideal G=slimgb(J);print("LINE5_GB_COMPLETE");print("GB_SIZE "+string(ncols(G)));print("GB_DIM "+string(dim(G)));if(dim(G)==0){print("GB_VDIM "+string(vdim(G)));}print(G);quit;\n';path=Path('work/3213_'+name+'_'+label+'.sing');path.write_text(script)
  try:
   rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=budget);Path('work/3213_'+name+'_'+label+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());rec={'line':name,'field':label,'status':'COMPLETED','GB_info':[l for l in rr.stdout.splitlines()if l.startswith('GB_')]}
  except subprocess.TimeoutExpired as exc:Path('work/3213_'+name+'_'+label+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT\n');rec={'line':name,'field':label,'status':'TIMEOUT_NO_CONCLUSION'}
  results.append(rec);print('THREE_LINE_CONDITIONAL5_RESULT',rec,time.monotonic()-start,flush=True);Path('work/3213_conditional5_three_lines.json').write_text(json.dumps({'status':'CONDITIONAL5_THREE_PARAMETER_LINES_EXPLORATION_NOT_CLOSED_PROOF','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
