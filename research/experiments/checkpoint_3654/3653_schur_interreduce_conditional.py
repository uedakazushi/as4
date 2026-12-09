from pathlib import Path
import json,functools,itertools,subprocess,os,time
src=Path('work/3645_generic_conditional_QQ_CAS.py').read_text();exec(compile(src[:src.index('@functools.cache')],'fresh_original_conditional_C_and_Q','exec'));ls=[q.replace('ideal GQ=std(IQ);','ideal GQ=interred(IQ);').replace('QQ_CONDITIONAL_Q_GB_READY','Q_INTERRED_READY')for q in ls if'Q_VDIM='not in q]
@functools.cache
def pa(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 name='ss'+'_'.join(map(str,ix));terms=[]
 for k in range(1,len(ix)):terms.append(('+'if k%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[k]+1)+']*('+pa(ix[1:k]+ix[k+1:])+')')
 ls.append('poly '+name+'=reduce('+''.join(terms).lstrip('+')+',GQ);');return name
P=pa(tuple(range(6)));cf={(a,b):pa(tuple(i for i in range(6)if i not in(a,b)))for a in range(6)for b in range(a+1,6)};ps=[]
for i in range(6,12):
 for j in range(i+1,12):
  name='phi'+str(i)+'_'+str(j);terms=[P+'*C['+str(i+1)+','+str(j+1)+']']
  for a,b in cf:
   term=cf[a,b]+'*reduce(C['+str(a+1)+','+str(i+1)+']*C['+str(b+1)+','+str(j+1)+']-C['+str(b+1)+','+str(i+1)+']*C['+str(a+1)+','+str(j+1)+'],GQ)';terms.append(('+'if(a+b)%2==0 else'-')+term)
  ls.append('poly '+name+'=reduce('+''.join(terms)+',GQ);');ps.append(name)
ls+=['print("SCHUR_PF_READY");','ideal I=IQ,'+','.join(ps)+',zz*('+P+')-1;','ideal G=std(I);','print("SCHUR_GB_READY");','print("VDIM="+string(vdim(G)));','print("SIZE="+string(size(G)));','G;','print("SCHUR_DONE");','quit;'];text='\n'.join(ls)+'\n';env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';out=[]
for axis,budget in [(True,60),(False,120)]:
 ss=text
 if axis:ss=ss.replace('ring r=(0,x,y,t),','ring r=(0,x),').replace('short=0;','number y=0;number t=0;short=0;')
 name='axis'if axis else'full';prefix='work/3653_schur_conditional_'+name;Path(prefix+'.sing').write_text(ss)
 try:
  with open(prefix+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',prefix+'.sing'],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=budget)
 except subprocess.TimeoutExpired:status='TIMEOUT_NO_THEOREM'
 else:
  txt=Path(prefix+'.txt').read_text();status='STRICT_QQ_COMPLETED'if r.returncode==0 and'?'not in txt and'ERROR'not in txt and'SCHUR_DONE'in txt else'FAILED_NO_ADOPTION'
 q={'case':name,'status':status,'seconds_total':time.monotonic()-st,'budget':budget};out.append(q);Path('work/3653_schur_conditional_report.json').write_text(json.dumps(out,indent=2)+'\n');print(q,flush=True)
