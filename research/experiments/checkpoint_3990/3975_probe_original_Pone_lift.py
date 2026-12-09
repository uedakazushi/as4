from pathlib import Path
import json,itertools,functools,time,os,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,fmpq
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());p=1009;pt=[2,3,7];pc=fmpq_mpoly_ctx.get(('x','y','t'));Cctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),p);v=Cctx.gens();zero=Cctx.constant(0)
def ev(c):
 z=0
 for e,a in fmpq_mpoly(c,pc).to_dict().items():
  co=int(a.numerator)*pow(int(a.denominator),-1,p)%p
  for i,n in enumerate(e):co=co*pow(pt[i],int(n),p)%p
  z=(z+co)%p
 return z
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((ev(c)*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return Cctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 dd={}
 for m,a in fmpq_mpoly(s,qc).to_dict().items():
  co=int(a.numerator)*pow(int(a.denominator),-1,p)%p
  for i in range(3):co=co*pow(pt[i],int(m[12+i]),p)%p
  ee=tuple(int(e)for e in m[:12]);dd[ee]=(dd.get(ee,0)+co)%p
 Q.append(Cctx.from_dict(dd))
Pf=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));sources=Q+Pf+[P-1];assert len(sources)==31
stem='work/3975_original_Pone';lines=['ring r=1009,('+','.join('v'+str(j)for j in range(12))+'),dp;','short=0;','option(redSB);','ideal I='+','.join(str(a)for a in sources)+';','print("ORIGINAL_PONE_LIFT_BEGIN");','matrix T;','ideal G=liftstd(I,T);','print("ORIGINAL_PONE_LIFT_RETURNED");','matrix check=matrix(I)*T-matrix(G);','if(size(ideal(check))!=0){print("ERROR_LIFT_IDENTITY");quit;}','print("ORIGINAL_PONE_EXACT_GF_LIFT_IDENTITY");','print("ORIGINAL_PONE_DIM="+string(dim(G)));','print("ORIGINAL_PONE_LENGTH="+string(vdim(G)));','ideal B=kbase(G);','int i,j;','for(i=1;i<=size(B);i++){write("'+stem+'_basis.txt",string(B[i]));}','for(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){if(T[i,j]!=0){write("'+stem+'_lift.txt",string(i)+"|"+string(j)+"|"+string(T[i,j]));}}}','print("ORIGINAL_PONE_LIFT_DONE");','quit;'];Path(stem+'.sing').write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('ORIGINAL_PONE_INPUT_READY',time.monotonic()-st,flush=True)
try:
 r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',stem+'.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);out=r.stdout;status='GF_DISCOVERY_PASS'if r.returncode==0 and'?'not in out and'error'not in out.lower()and'ORIGINAL_PONE_LIFT_DONE'in out else'REJECTED'
except subprocess.TimeoutExpired as e:status='TIMEOUT';out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'')
Path(stem+'_output.txt').write_text(out);Path(stem+'_report.json').write_text(json.dumps({'status':status,'scope':'GF discovery only/unconditional threeL NOTassumed/P normalized1','seconds':time.monotonic()-st,'output':out},indent=2)+'\n');print(status,time.monotonic()-st,out[-1500:],flush=True)
