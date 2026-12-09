from pathlib import Path
import gzip,json,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();v=g[:12];zero=ctx.constant(0);one=ctx.constant(1);fam=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());C=[[zero]*12 for _ in range(12)];import itertools,functools
for row,(i,j)in zip(fam['global_kernel_numerator'],itertools.combinations(range(12),2)):
 a=sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=a;C[j][i]=-a
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());eq=Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]+[str(pf(tuple(range(6))+(j,k)))for j,k in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));Ls=[str(sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(row)),zero))for row in fam['linear_rows']];lines=['ring r=(0,x,y,t),('+','.join('v'+str(j)for j in range(12))+',zp),dp;','short=0;','option(redSB);','ideal I='+','.join(eq)+',zp*('+str(P)+')-1;','ideal G=std(I);','print("GLOBAL_ORIGINAL_DIM="+string(dim(G)));','print("GLOBAL_ORIGINAL_LENGTH="+string(vdim(G)));']
for j,L in enumerate(Ls):lines+=['print("GLOBAL_ORIGINAL_L'+str(j)+'_REMAINDER");','reduce('+L+',G);']
lines+=['print("GLOBAL_ORIGINAL_DONE");','quit;'];Path('work/3919_global_augmented_QQ.sing').write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3919_global_augmented_QQ.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);out=run.stdout;status='STRICT_PASS'if run.returncode==0 and'?'not in out and'error'not in out.lower()and'GLOBAL_ORIGINAL_DONE'in out else'REJECTED_OUTPUT'
except subprocess.TimeoutExpired as e:status='TIMEOUT';out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'')
Path('work/3919_global_augmented_QQ_output.txt').write_text(out);Path('work/3919_global_augmented_QQ_report.json').write_text(json.dumps({'scope':'Exploratory genericQQ(x,y,t) augmentedoriginal Q15+border15/Punit, noLassumption','status':status,'output':out,'seconds':time.monotonic()-st},indent=2)+'\n');print(status,time.monotonic()-st,out[-1500:],flush=True)
