from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st0=time.monotonic();s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index("p=inp['prime']")];exec(compile(s,'fresh_mu3_xy_one_split','exec'))
a=[0,1,1,2,0,2,2,0,1,1,2,0];af=[a[j]for j in free];rr=[1,2,0,0,1,2,1,1,2,2,0,0];coefs={};maxpowers=[]
def scalar(q):return '('+str(q)+')'
def term(c,e):return scalar(c)if e==0 else scalar(c)+'*qq^('+str(e)+')'
def print_poly(d):
 out=[]
 for (m,e),c in sorted(d.items()):
  if not c:continue
  parts=[term(c,e)]+['u'+str(i)+('^'+str(k)if k!=1 else'')for i,k in enumerate(m)if k];out.append('*'.join(parts))
 return '+'.join(out)or'0'
base=['ring r=(0,qq),(z,'+','.join('u'+str(j)for j in range(9))+'),dp;','short=0;','option(redSB);','matrix C[12][12];']
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 out={}
 for k in range(9):
  q=sum((fmpq_mpoly(ss,pc)*B[v][k]for v,ss in enumerate(row)if ss!='0'),pc.constant(0))
  for ex,c in q.to_dict().items():
   if ex[2]:continue
   power=int(ex[0])-int(ex[1])+af[k]-rr[i]-rr[j];assert power%3==0,(i,j,k,ex,power)
   m=tuple(int(v==k)for v in range(9));key=(m,power//3);out[key]=out.get(key,fmpq(0))+c
 out={key:c for key,c in out.items()if c};coefs[str(i)+','+str(j)]=[[list(m),e,str(c)]for(m,e),c in sorted(out.items())];base+=['C['+str(i+1)+','+str(j+1)+']='+print_poly(out)+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
# Original v coordinates after u_k -> x^a_k u_k, represented as Laurent x polynomials.
vs=[]
for row in B:
 dd={}
 for k,q in enumerate(row):
  for ex,c in q.to_dict().items():
   if ex[2]:continue
   m=tuple(int(v==k)for v in range(9));e=int(ex[0])-int(ex[1])+af[k];key=(m,e);dd[key]=dd.get(key,fmpq(0))+c
 vs.append({key:c for key,c in dd.items()if c})
def mul(dd,ee):
 out={}
 for(m,e),c in dd.items():
  for(n,f),d in ee.items():
   key=(tuple(a+b for a,b in zip(m,n)),e+f);out[key]=out.get(key,fmpq(0))+c*d
 return{key:c for key,c in out.items()if c}
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));qmetadata=[]
for key,ss in enumerate(Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]):
 dd={}
 for ex,c in fmpq_mpoly(ss,src).to_dict().items():
  if ex[14]:continue
  termd={((0,)*9,int(ex[12])-int(ex[13])):c}
  for k in range(12):
   for repeat in range(int(ex[k])):termd=mul(termd,vs[k])
  for ky,v in termd.items():dd[ky]=dd.get(ky,fmpq(0))+v
 dd={ky:c for ky,c in dd.items()if c};characters={e%3 for m,e in dd};assert len(characters)<=1;char=next(iter(characters),0);out={(m,(e-char)//3):c for(m,e),c in dd.items()};base.append('poly q'+str(key)+'='+print_poly(out)+';');qmetadata.append({'key':key,'removed_x_character':char,'terms':[[list(m),e,str(c)]for(m,e),c in sorted(out.items())]})
@functools.cache
def pf(ix):
 if not ix:return'1'
 if len(ix)==2:return'C['+str(ix[0]+1)+','+str(ix[1]+1)+']'
 ts=[]
 for j in range(1,len(ix)):ts.append(('+'if j%2 else'-')+'C['+str(ix[0]+1)+','+str(ix[j]+1)+']*('+pf(ix[1:j]+ix[j+1:])+')')
 nm='p'+'_'.join(map(str,ix));base.append('poly '+nm+'='+''.join(ts).lstrip('+')+';');return nm
P=pf(tuple(range(6)));source=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+['q'+str(j)for j in range(15)]
for name,chart in [('v11_one','u8-1'),('v11_zero','u8')]:
 lines=base+['ideal I='+','.join(source)+','+chart+',z*'+P+'-1;','print("MU3_CURVE_QQ_DATA_READY");','ideal G=std(I);','print("MU3_'+name+'_DIM="+string(dim(G)));','print("MU3_'+name+'_VDIM="+string(vdim(G)));','print("MU3_'+name+'_GENERATORS="+string(size(G)));','print(G);','print("MU3_CURVE_QQ_GEOMETRY_DONE");','quit;'];Path('work/4236_mu3_xy_one_'+name+'.sing').write_text('\n'.join(lines)+'\n')
Path('work/4236_mu3_xy_one_export.json').write_text(json.dumps({'status':'EXACT_MU3_LAURENT_CONGRUENCE_AND_SOURCE_DESCENT_ONLY','parameter':'qq=x^3','free_x_weights':af,'C_row_x_weights':rr,'C_coefficients':coefs,'quadric_coefficients':qmetadata,'seconds':time.monotonic()-st0},indent=2)+'\n');print('EXACT_MU3_CURVE_DESCENT_PREPARED',time.monotonic()-st0)
