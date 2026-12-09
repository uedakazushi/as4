from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();names=('x','y')+tuple('V'+str(j)for j in range(12));ctx=fmpq_mpoly_ctx.get(names,ordering='lex');x,y,*V=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
def param(s):return fmpq_mpoly(s.replace('**','^').replace('t','0'),ctx)
family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));N=[[param(s)for s in row]for row in family['global_kernel_numerator']];pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']]
for (i,j),row in zip(pairs,N):
 for k,p in enumerate(row):assert all((2*ex[0]+4*ex[1]+vc[k])%6==(fw[i]+fw[j])%6 for ex in p.monoms())
C=[[z for _ in range(12)]for _ in range(12)]
for (i,j),row in zip(pairs,N):C[i][j]=sum((a*b for a,b in zip(row,V)),z);C[j][i]=-C[i][j]
ss=[[z]*6 for _ in range(16)];kk=[[z]*6 for _ in range(16)]
for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,x),(2,y/2),(8,y/2)]]):
 for at,a in entries:ss[at][n]=a
for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=o;kk[4*b+a][n]=-o
gw=[0,5,2,1]
for row in range(16):
 a,b=divmod(row,4)
 for j in range(6):
  for co,weight in[(ss[row][j],fw[j]),(kk[row][j],fw[j+6])]:assert all((2*ex[0]+4*ex[1]+weight)%6==(gw[a]+gw[b])%6 for ex in co.monoms())
WR=[];WI=[]
for row,col in itertools.product(range(16),repeat=2):
 re=z;im=z
 for i,j in itertools.product(range(6),repeat=2):
  re+=ss[row][i]*C[i][j]*ss[col][j]-kk[row][i]*C[i+6][j+6]*kk[col][j]
  im+=ss[row][i]*C[i][j+6]*kk[col][j]+kk[row][i]*C[i+6][j]*ss[col][j]
 WR.append(re);WI.append(im)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));TV=[sum((param(s)*v for s,v in zip(row,V)),z)for row in ref['reflection_T']];sub=[y,x,*TV]
for a,b,c,d in itertools.product(range(4),repeat=4):
 j=64*a+16*b+4*c+d;k=64*(3-a)+16*(3-b)+4*(3-c)+3-d
 assert WR[j].compose(*sub)==WR[k]and WI[j].compose(*sub)==WI[k]
Hctx=fmpq_mpoly_ctx.get(('H','x','y','n','q','I'));H,X,Y,n,q,I=Hctx.gens();hc=H**3-Y*H*H+X*H-1;alpha=-4*H**3+3*H*H*Y-1;assert alpha+4*hc==-Y*H*H+4*X*H-5
Delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27;assert Delta.compose(H,n,n,n,q,I)==(n-3)**3*(n+1)
# xy1, x³=q gives Delta=-4(q+1)^2/q.
assert q*(-8-4*(q+I))+4*(q+1)**2==-4*(q*I-1)
report={'status':'PASS_GLOBAL_TZERO_ALL12_KERNEL_D_WEIGHTS_AND_ALL256_J_TENSOR_IDENTITIES','compact_D_weights':vc,'global_J_raw_compact_matrix_source':'reflection_T','all_global_tzero_W256_real_imag_J_identities':True,'all_originalN_792_D_covariances':True,'all_SS_K_frame_covariances':True,'marked_root_alpha_remainder':'alpha+4hc=-yH²+4xH-5, degree<=2 cannot vanish on all3distinct roots','diagonal_Delta':'(n-3)^3(n+1)','xy1_Delta':'-4(q+1)^2/q','seconds':time.monotonic()-st};Path('work/5481_global_tzero_synthesis_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
