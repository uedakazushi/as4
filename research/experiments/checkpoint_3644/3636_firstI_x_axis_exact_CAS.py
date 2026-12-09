from pathlib import Path
import json,functools,itertools,time,os,subprocess,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Q=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x',),ordering='lex');g=ctx.gens();v=g[:12];x=g[-1];z=ctx.constant(0);src=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');param=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');C=[[z for _ in range(12)]for _ in range(12)]
for k,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(c,param).compose(x,z,z)*v[a]for a,c in enumerate(D['global_kernel_numerator'][k])if c!='0'),z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),z)
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+q)for q in itertools.combinations(range(6,12),2)];qs=[fmpq_mpoly(q,src).compose(*v,x,z,z)for q in Q['known_six_quadrics']+[a['quadric']for a in Q['records']]+[Q['reflected_quadric']]];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';out=[]
for boundary,budget in [(True,90),(False,150)]:
 name='boundary_v11zero'if boundary else'normalized_v11one';poly=[a.compose(*v[:11],z if boundary else ctx.constant(1),x)for a in qs+phis];PP=P.compose(*v[:11],z if boundary else ctx.constant(1),x);lines=['ring r=(0,x),('+','.join('v'+str(j)for j in range(11))+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in poly if q)+',zz*('+str(PP)+')-1;','print("AXIS_INPUT_READY");','ideal G=std(I);','print("AXIS_GB_READY");','print("GB_SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','G;','print("AXIS_DONE");','quit;'];source=Path('work/3636_axis_'+name+'.sing');source.write_text('\n'.join(lines)+'\n');prefix='work/3636_axis_'+name
 try:
  with open(prefix+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(source)],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=budget)
 except subprocess.TimeoutExpired:status='TIMEOUT_NO_THEOREM'
 else:
  txt=Path(prefix+'.txt').read_text();status='STRICT_QQ_CAS_COMPLETED'if r.returncode==0 and'?'not in txt and'AXIS_DONE'in txt and'error'not in txt.lower()else'FAILED_NOT_ADOPTED'
 rep={'chart':name,'status':status,'timeout_seconds':budget,'seconds_total':time.monotonic()-st};out.append(rep);print(rep,flush=True);Path('work/3636_axis_probe_report.json').write_text(json.dumps(out,indent=2)+'\n')
