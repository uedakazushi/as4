from pathlib import Path
import json,gzip,itertools,subprocess,os,time,signal
st=time.monotonic();lines=[s.strip().rstrip(';')for s in Path('work/3960_reconstructed_matrices.txt').read_text().splitlines()if s.strip()];assert len(lines)==1152
D=json.loads(Path('work/3958_Pzero_M4_closure.json').read_text());basis=[tuple(b)for b in D['quotient_basis_exponents']];bidx={b:i for i,b in enumerate(basis)}
def mstr(e):return '*'.join('u'+str(i)+('^'+str(n)if n!=1 else'')for i,n in enumerate(e)if n)or'1'
def normal(ex):
 for i in range(8):
  if not ex[i]:continue
  b=list(ex);b[i]-=1;b=tuple(b)
  if b in bidx:
   col=bidx[b];return '+'.join('('+lines[i*144+k*12+col]+')*('+mstr(be)+')'for k,be in enumerate(basis))
 raise AssertionError(ex)
minimal=[]
for degree in [2,3]:
 for tt in itertools.combinations_with_replacement(range(8),degree):
  e=[0]*8
  for i in tt:e[i]+=1
  e=tuple(e)
  if e in bidx:continue
  if degree==3:
   ok=True
   for i in range(8):
    if not e[i]:continue
    a=list(e);a[i]-=1
    if tuple(a)not in bidx:ok=False;break
   if not ok:continue
  minimal.append(e)
assert len(minimal)==36
H=[mstr(e)+'-('+normal(e)+')'for e in minimal]
# Independent full compact source reconstruction uses the global polynomial split basis.
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));vv=ctx.gens();v=vv[:12];x,y,t=vv[12:];fresh=json.loads(gzip.decompress(Path('work/3962_fresh_compact_sources.json.gz').read_bytes()));polys=[fmpq_mpoly(ss,ctx)for ss in fresh['source']];free=[0,1,3,4,5,6,8,9,11]
def pstr(a):
 out=[]
 for ex,c in a.to_dict().items():
  e=[int(ex[j])for j in free[:8]];assert sum(e)+int(ex[11])==sum(ex[:12]);fac=['('+str(c)+')',mstr(e)]+[nm+('^'+str(int(n))if n!=1 else'')for nm,n in zip(['x','y','t'],ex[12:])if n];out.append('*'.join(fac))
 return '+'.join(out)or'0'
stem='work/3961_exact_Pzero_quotient';script=['ring r=(0,x,y,t),(u7,u6,u5,u4,u3,u2,u1,u0),dp;','short=0;','option(redSB);','ideal Hraw='+','.join(H)+';','attrib(Hraw,"isSB",0);','print("EXACT_QUOTIENT_STD_BEGIN");','ideal H=std(Hraw);','print("EXACT_QUOTIENT_STD_DONE");','ideal original='+','.join(pstr(a)for a in polys)+';','if(size(reduce(original,H))!=0){print("ERROR_FORWARD_INCLUSION");quit;}','print("EXACT_ALL49_SOURCE_REDUCTIONS_ZERO");','print("EXACT_DIM="+string(dim(H)));','print("EXACT_LENGTH="+string(vdim(H)));','write("'+stem+'_GB.sing","ideal H="+string(H)+";");','print("EXACT_QUOTIENT_DONE");','quit;'];Path(stem+'.sing').write_text('\n'.join(script)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('EXACT_VALIDATION_INPUT_READY',time.monotonic()-st,flush=True)
with Path(stem+'_output.txt').open('w')as f:
 proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=2','-q',stem+'.sing'],env=env,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
 try:proc.wait(timeout=600);status='FINISHED'
 except subprocess.TimeoutExpired:status='TIMEOUT';os.killpg(proc.pid,signal.SIGKILL);proc.wait()
out=Path(stem+'_output.txt').read_text();passed=proc.returncode==0 and'?'not in out and'error'not in out.lower()and all(s in out for s in ['EXACT_QUOTIENT_STD_DONE','EXACT_ALL49_SOURCE_REDUCTIONS_ZERO','EXACT_DIM=0\n','EXACT_LENGTH=12\n','EXACT_QUOTIENT_DONE']);rep={'status':'PASS_EXACT_12_DIMENSIONAL_PZERO_QUOTIENT'if passed else status,'returncode':proc.returncode,'seconds':time.monotonic()-st,'output_tail':out[-2500:],'scope':'ThreeL assumed/generic3params. Proposal interpolation not trusted; exact std,49 forward reductions,dim0len12 required. Fresh original49 source rebuilt3962; positive upper minors independently replayed3963. Permanent proof/verification integration remains.'};Path(stem+'_report.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep,flush=True)
