from pathlib import Path
import json,functools,itertools,os,subprocess,time
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Q=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));free=[1,3,4,5,6,7,8,9];ls=['ring r=(0,x,y,t),('+','.join('v'+str(j)for j in free)+',zz),dp;','short=0;','option(redSB);','poly v11=1;']
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 terms=['('+c+')*v'+str(k)for k,c in enumerate(row)if k!=j and c!='0'];ls.append('poly v'+str(j)+'=-('+'+'.join(terms)+')/('+row[j]+');')
for j,row in enumerate(D['linear_rows']):ls.append('if('+ '+'.join('('+c+')*v'+str(k)for k,c in enumerate(row)if c!='0')+'!=0){print("ERROR_LINEAR_'+str(j)+'");quit;}')
qs=Q['known_six_quadrics']+[q['quadric']for q in Q['records']]+[Q['reflected_quadric']];ls+=['ideal IQ='+','.join(qs)+';','print("QQ_CONDITIONAL_INPUT_READY");','ideal GQ=std(IQ);','print("QQ_CONDITIONAL_Q_GB_READY");','print("Q_VDIM="+string(vdim(GQ)));','matrix C[12][12];']
from sys import path
path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
for k,(i,j)in enumerate(PAIRS):
 terms=['('+c+')*v'+str(a)for a,c in enumerate(D['global_kernel_numerator'][k])if c!='0'];ls+=['C['+str(i+1)+','+str(j+1)+']='+('+'.join(terms)or'0')+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 name='p'+'_'.join(map(str,ix));terms=[]
 for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 ls.append('poly '+name+'=reduce('+''.join(terms).lstrip('+')+',GQ);');return name
P=pf(tuple(range(6)));ps=[pf(tuple(range(6))+ij)for ij in itertools.combinations(range(6,12),2)];ls+=['print("QQ_CONDITIONAL_PF_READY");','ideal I=GQ,'+','.join(ps)+',zz*('+P+')-1;','ideal G=std(I);','print("QQ_CONDITIONAL_FULL_GB_READY");','print("VDIM="+string(vdim(G)));','print("SIZE="+string(size(G)));','G;','print("QQ_CONDITIONAL_DONE");','quit;'];source=Path('work/3645_generic_conditional.sing');source.write_text('\n'.join(ls)+'\n');print('SOURCE_READY',len(ls),source.stat().st_size,time.monotonic()-st,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 with open('work/3645_generic_conditional.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(source)],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=150)
except subprocess.TimeoutExpired:status='TIMEOUT150_NO_THEOREM'
else:
 txt=Path('work/3645_generic_conditional.txt').read_text();status='STRICT_QQ_GENERIC_COMPLETED'if r.returncode==0 and'?'not in txt and'ERROR'not in txt and'QQ_CONDITIONAL_DONE'in txt else'FAILED_NO_ADOPTION'
R={'status':status,'seconds':time.monotonic()-st,'scope':'Conditional on known three linear_rows, normalizedv11one/Punit. Even vdim12 here does not alone exclude v11zero; use projective no-infinity minor for that.'};Path('work/3645_generic_conditional_report.json').write_text(json.dumps(R,indent=2)+'\n');print(R,flush=True)
