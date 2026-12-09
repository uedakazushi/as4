from pathlib import Path
import re,subprocess,os,time,json
st=time.monotonic();s=Path('work/3645_generic_conditional.sing').read_text();s=s.replace('ideal GQ=std(IQ);','ideal GQ=IQ;').replace('print("QQ_CONDITIONAL_Q_GB_READY");','print("DIRECT_Q_GENERATORS_ONLY");').replace('print("Q_VDIM="+string(vdim(GQ)));','');s=re.sub(r'(poly p[0-9_]+=)reduce\((.*),GQ\);',r'\1\2;',s);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';out=[]
for axis,budget in [(True,90),(False,150)]:
 text=s
 if axis:text=text.replace('ring r=(0,x,y,t),','ring r=(0,x),').replace('short=0;','number y=0;number t=0;short=0;')
 name='axis'if axis else'full';prefix='work/3649_direct_conditional_'+name;Path(prefix+'.sing').write_text(text)
 try:
  with open(prefix+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',prefix+'.sing'],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=budget)
 except subprocess.TimeoutExpired:status='TIMEOUT_NO_THEOREM'
 else:
  txt=Path(prefix+'.txt').read_text();status='STRICT_QQ_COMPLETED'if r.returncode==0 and'?'not in txt and'ERROR'not in txt and'QQ_CONDITIONAL_DONE'in txt else'FAILED_NO_ADOPTION'
 q={'case':name,'status':status,'timeout':budget,'seconds_total':time.monotonic()-st};out.append(q);Path('work/3649_direct_conditional_report.json').write_text(json.dumps(out,indent=2)+'\n');print(q,flush=True)
