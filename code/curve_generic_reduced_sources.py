"""Original saturated affine sources after the two proved generic linear conditions."""
from flint import fmpq_mpoly_ctx,fmpq
import itertools,functools
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
NAMES=('u0','u3','u4','u5','u6','u7','z')
def original_reduced_sources(ROOT,inp):
 data=fresh_mu3_curve_sources(ROOT,inp);ctx=fmpq_mpoly_ctx.get(('qq',)+NAMES);q,u0,u3,u4,u5,u6,u7,z=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);D=q*(3*q-14);a=u3+18*q*u5+2*q*u6;b=7*u3-(2*q+8)*u5-4*u6+2;N1=-(q+2)*a-5*q*b;N2=-3*q*b-4*a;U=[D*u0,N1,N2,D*u3,D*u4,D*u5,D*u6,D*u7,D]
 assert 3*q*U[1]-5*q*U[2]+U[3]+18*q*U[5]+2*q*U[6]==0
 assert -4*U[1]+(q+2)*U[2]+7*U[3]-(2*q+8)*U[5]-4*U[6]+2*U[8]==0
 cs=-min(e for ts in data['C_coefficients'].values()for m,e,c in ts)
 def pull(ts,shift):
  out=zero
  for m,e,c in ts:
   v=ctx.constant(fmpq(c))*q**(int(e)+shift)
   for j,k in enumerate(m):
    if k:v*=U[j]**int(k)
   out+=v
  return out
 C=[[zero]*12 for _ in range(12)]
 for key,ts in data['C_coefficients'].items():
  i,j=map(int,key.split(','));C[i][j]=pull(ts,cs);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 Q=[pull(r['terms'],-min(e for m,e,c in r['terms']))for r in data['quadric_coefficients']];P=pf(tuple(range(6)));h=q**cs*D;I=Q+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[z*P-h**3];assert len(I)==31 and P and h
 base=data['base'].copy();base[0]='ring r=(0,qq),('+','.join(NAMES)+'),dp;\npoly u8=1;\npoly u1=('+str(N1)+')/('+str(D)+');\npoly u2=('+str(N2)+')/('+str(D)+');'
 lines=base+['ideal I='+','.join([s for s in data['source']if s.startswith('q')]+[s for s in data['source']if not s.startswith('q')]+['z*'+data['P']+'-1'])+';','for(int aa=1;aa<=size(I);aa++){I[aa]=cleardenom(I[aa]);}','ideal G=std(I);','print("CERT_G_BEGIN");','for(int bb=1;bb<=size(G);bb++){print(string(G[bb]));}','print("CERT_G_END");','print("CERT_DONE");','quit;']
 return {'context':ctx,'generators':I,'C_common_q_shift':cs,'common_linear_determinant':str(D),'U1_numerator':str(N1),'U2_numerator':str(N2),'saturation_generator':str(I[-1]),'CAS_source':'\n'.join(lines)+'\n'}
