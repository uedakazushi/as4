from pathlib import Path
import subprocess,os,json,time
st=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';records=[]
for chart in ['one','zero']:
 old=Path('work/3421_half_QQ7_'+chart+'.sing').read_text();tail='matrix W=lift(I,G);matrix D=matrix(I)*W-matrix(G);for(j=1;j<=ncols(D);j++){if(D[1,j]!=0){ERROR("bad literal lift entry");}}int k;for(j=1;j<=ncols(G);j++){for(k=1;k<=size(I);k++){if(W[k,j]!=0){print("LIFT "+string(j-1)+" "+string(k-1)+" "+string(W[k,j]));}}}quit;\n';new=old.replace('quit;\n',tail);name='work/3423_half_cover_'+chart;Path(name+'.sing').write_text(new);print('START',chart,time.monotonic()-st,flush=True)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=45)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');print('TIMEOUT',chart,flush=True);continue
 Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);errors=[l for l in r.stdout.splitlines()if l.lstrip().startswith('?')];assert not errors,(chart,errors)
 targets=[l[3:]for l in r.stdout.splitlines()if l.startswith('GB ')];w=[[]for _ in targets]
 for l in r.stdout.splitlines():
  if l.startswith('LIFT '):a,b,c=l[5:].split(' ',2);w[int(a)].append({'source':int(b),'coefficient':c.replace('^','**')})
 records.append({'chart':chart,'targets':targets,'identities':w});print('LIFT_FOUND',chart,len(targets),sum(map(len,w)),len(r.stdout),time.monotonic()-st,flush=True)
Path('work/3423_half_cover_lift.json').write_text(json.dumps({'status':'LITERAL_QQ_LIFT_NEEDS_INDEPENDENT_NATIVE_REPLAY','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
