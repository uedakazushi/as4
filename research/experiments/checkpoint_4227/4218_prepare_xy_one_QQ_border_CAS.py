from pathlib import Path
import functools,itertools,json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
st0=time.monotonic();s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index("p=inp['prime']")];exec(compile(s,'fresh_QQ_global_split','exec'))
base=['ring r=(0,x),(z,'+','.join('u'+str(j)for j in range(9))+'),dp;','short=0;','option(redSB);','number y=1/x;','number t=0;']
for j,row in enumerate(B):base.append('poly v'+str(j)+'='+('+'.join('('+str(q)+')*u'+str(k)for k,q in enumerate(row)if q)or'0')+';')
base.append('matrix C[12][12];')
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q='+'.join('('+ss+')*v'+str(k)for k,ss in enumerate(row)if ss!='0')or'0';base+=['C['+str(i+1)+','+str(j+1)+']='+q+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
@functools.cache
def pf(ix):
 if not ix:return '1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 terms=[]
 for j in range(1,len(ix)):terms.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 name='p'+'_'.join(map(str,ix));base.append('poly '+name+'='+''.join(terms).lstrip('+')+';');return name
P=pf(tuple(range(6)));source=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]
qs=Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]
for j,ss in enumerate(qs):base.append('poly q'+str(j)+'='+ss+';')
source+=['q'+str(j)for j in range(15)]
for name,chart in [('v11_one','u8-1'),('v11_zero','u8')]:
 lines=base+['ideal I='+','.join(source)+','+chart+',z*'+P+'-1;','print("QQ_BORDER_DATA_READY");','ideal G=std(I);','print("QQ_XY_ONE_'+name+'_DIM="+string(dim(G)));','print("QQ_XY_ONE_'+name+'_VDIM="+string(vdim(G)));','print("QQ_XY_ONE_'+name+'_GENERATORS="+string(size(G)));','print(G);','print("QQ_XY_ONE_GEOMETRY_DONE");','quit;'];Path('work/4218_xy_one_'+name+'.sing').write_text('\n'.join(lines)+'\n')
print('PREPARED_QQ_X_CURVE_CAS',len(base),time.monotonic()-st0)
