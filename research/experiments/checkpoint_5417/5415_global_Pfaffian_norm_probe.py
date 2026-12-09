from pathlib import Path
import sys,json,itertools,time
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
st=time.monotonic();m=construct_homogeneous_candidate_model('.');ctx=m['ctx'];S,C,f,I,H,y=ctx.gens();pa=m['P'].compose(ctx.constant(1),C,f,I,H,y)
c=fmpq_mpoly_ctx.get(('z','c','Iu','J','u','v'));z,cc,Iu,J,u,v=c.gens();zero=c.constant(0);Pu=zero
for ex,co in pa.to_dict().items():
 assert ex[0]==0 and ex[2]%2==0
 he=ex[1]+ex[2]-ex[3]+ex[4]-2*ex[5];assert he%3==0
 k=int(he//3);Pu+=co*cc**int(ex[1])*z**int(ex[2]//2)*v**int(ex[5])*(u**k if k>=0 else Iu**(-k))
B=8*u*u-10*u*v+3*v*v+6*u-4*v+1;csol=-(16*u*u-10*u*v+v*v+6*u-1+B*z)*Iu*J/8
Psub=Pu.compose(z,csol,Iu,J,u,v);hi=int(max(ex[2]for ex in Psub.monoms()));hj=int(max(ex[3]for ex in Psub.monoms()));Pnum=zero
for ex,co in Psub.to_dict().items():
 assert not ex[1];Pnum+=co*z**int(ex[0])*u**int(ex[4]+hi-ex[2])*v**int(ex[5])*(u-1)**int(hj-ex[3])
A=-4*u+3*v-1;b=12*u*u-16*u*v+3*v*v+24*u-10*v-1;T=8*u*u-8*u*v+v*v+40*u-6*v+1;F=A*A*z*z+2*b*z+T
uv=fmpq_mpoly_ctx.get(('u','v'));U,V=uv.gens();Z=uv.constant(0)
def coefficients(q):
 n=int(q.degrees()[0]);out=[]
 for j in range(n+1):out.append(uv.from_dict({(int(ex[4]),int(ex[5])):co for ex,co in q.to_dict().items()if ex[0]==j}))
 return out
p,q=coefficients(Pnum),coefficients(F);n=len(p)-1;d=len(q)-1;N=n+d;M=[[Z for _ in range(N)]for _ in range(N)]
for row in range(d):
 for j,co in enumerate(reversed(p)):M[row][row+j]=co
for row in range(n):
 for j,co in enumerate(reversed(q)):M[d+row][row+j]=co
result=Z
for perm in itertools.permutations(range(N)):
 term=uv.constant((-1)**sum(perm[a]>perm[b]for a in range(N)for b in range(a+1,N)))
 for row,col in enumerate(perm):term*=M[row][col]
 result+=term
print('P_LAURENT_C',str(Pu),'CLEAR_POWERS',hi,hj,'P_F_DEG',n,'RESULTANT_TERMS',len(result),flush=True)
print('RESULTANT_FACTORS',str(result.factor()),'TIME',time.monotonic()-st,flush=True)
report={'P_in_D_invariants':str(Pu),'P_Csol_clear_u_power':hi,'P_Csol_clear_u_minus1_power':hj,'P_Csol_numerator':str(Pnum),'surface_F':str(F),'resultant_coefficients':str(result),'resultant_factorization':str(result.factor()),'seconds':time.monotonic()-st};Path('work/5415_global_Pfaffian_norm_probe.json').write_text(json.dumps(report,indent=2)+'\n')
