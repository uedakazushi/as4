from pathlib import Path
import gzip,json,os,subprocess,time,signal
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();raw=[s.strip().rstrip(';')for s in Path('work/3965_reconstructed_trace.txt').read_text().splitlines()if s.strip()];assert len(raw)==54;D=json.loads(gzip.decompress(Path('work/3962_fresh_compact_sources.json.gz').read_bytes()));C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));free=[0,1,3,4,5,6,8,9,11]
def pstr(ss):
 out=[]
 for e,c in fmpq_mpoly(ss,C).to_dict().items():
  ex=[int(e[j])for j in free[:8]];assert sum(ex)+int(e[11])==sum(e[:12]);fac=['('+str(c)+')']+[('u'+str(i)+('^'+str(n)if n!=1 else''))for i,n in enumerate(ex)if n]+[nm+('^'+str(int(n))if n!=1 else'')for nm,n in zip(['x','y','t'],e[12:])if n];out.append('*'.join(fac))
 return '+'.join(out)or'0'
lines=['ring source=(0,x,y,t),(u7,u6,u5,u4,u3,u2,u1,u0,h),dp;','short=0;','ideal original='+','.join(pstr(s)for s in D['source'])+';',*['poly original'+str(j)+'=original['+str(j)+'];'for j in range(1,50)],'ring target=(0,x,y,t),(h),dp;','short=0;','poly F=h^6+'+'+'.join('('+raw[j]+')*h^'+str(j)for j in range(6))+';','ideal G=std(F);','print("TRACE_EXACT_SEXTIC_DEFINED");']
for i in range(8):lines+=['poly A'+str(i)+'='+'+'.join('('+raw[6+6*i+j]+')*h^'+str(j)for j in range(6))+';']
lines+=['print("TRACE_EXACT_COORDINATES_DEFINED");','map ev=source,'+','.join('A'+str(i)for i in reversed(range(8)))+',h;','int j;','poly rem;',*[('print("TRACE_SOURCE_BEGIN='+str(j)+'");rem=reduce(ev(original'+str(j)+'),G);if(rem!=0){print("ERROR_NONZERO_SOURCE='+str(j)+'");quit;}print("TRACE_SOURCE_PASS='+str(j)+'");')for j in range(1,50)],'poly hcheck=reduce(2*A3*h+A2-y*A3+2*t*A4-2*A5,G);','if(hcheck!=0){print("ERROR_H_RECOVERY");quit;}','print("TRACE_EXACT_ALL49_SOURCE_AND_H_RECOVERY_PASS");','print("TRACE_REDUCED_LENGTH="+string(vdim(G)));','print("TRACE_EXACT_DONE");','quit;'];stem='work/3980_reduced_trace_sources';Path(stem+'.sing').write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('EXACT_REDUCED_SOURCE_INPUT_READY',time.monotonic()-st,flush=True)
with Path(stem+'_output.txt').open('w')as f:
 proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=2','-q',stem+'.sing'],env=env,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
 try:proc.wait(timeout=600);status='FINISHED'
 except subprocess.TimeoutExpired:status='TIMEOUT';os.killpg(proc.pid,signal.SIGKILL);proc.wait()
out=Path(stem+'_output.txt').read_text();passed=proc.returncode==0 and'?'not in out and'error'not in out.lower()and'TRACE_EXACT_ALL49_SOURCE_AND_H_RECOVERY_PASS'in out and'TRACE_REDUCED_LENGTH=6\n'in out and'TRACE_EXACT_DONE'in out;report={'status':'PASS_EXACT_REDUCED_SEXTIC_SOURCE_IDENTITIES'if passed else status,'returncode':proc.returncode,'seconds':time.monotonic()-st,'output_tail':out[-2500:],'scope':'Reduced6dim Pzero quotient proposal only. Does NOTyet construct12dim B. Need tangent extension and surjectivity for12.'};Path(stem+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
