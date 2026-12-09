from pathlib import Path
import json,sys
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
c=fmpq_mpoly_ctx.get(('f','I','H','C','y'));f,I,H,C,y=c.gens();z=c.constant(0);r=lambda q:divmod(q,H*I-1)[1]
x=I+y*H-H*H;A=2*H*(y-2*H-C);D=-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3
im=[A,H,C,D,f,f*I*I,2*f*I,w,x,y];Q=[r(q.compose(*im))for q in src[:30]];PP=r(P.compose(*im));a=(H-y)*(2*H**3-H*H*y+1);b=4*H**4*C*C+(12*H**5-4*H**4*y)*C+10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y;rhs=-b
assert not r(H**3*Q[1]+2*(a*f*f+b))
def remainder(q,n):
 out=z;quo=z
 for ex,co in q.to_dict().items():
  k=ex[0]//2;assert k<=n;ee=(ex[0]%2,)+ex[1:];base=c.from_dict({ee:co});out+=base*rhs**k*a**(n-k)
  quo+=base*a**(n-k)*sum(((a*f*f)**(k-1-j)*rhs**j for j in range(k)),z)
 out=r(out);assert not r(a**n*q-out-(a*f*f-rhs)*quo);return out

def clear(q):
 if not q:return q
 n=max(ex[1]for ex in q.monoms());out=z
 for ex,co in q.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=c.from_dict({tuple(ee):co})
 return out
N=[remainder(q,2)for q in Q[15:]];g=z
for k,v in enumerate(N):
 v=clear(v)
 if not v:print('PHI',k,'ZERO',flush=True);continue
 degrees={ex[0]for ex in v.monoms()};assert degrees in[{0},{1}]
 if degrees=={1}:v=v//f
 g=g.gcd(v)
 co,fac=v.factor();print('PHI',k,'factorstats',[(int(q.degrees()[3]),len(q))for q,m in fac],flush=True)
 if k in[0,2,7,12]:print('SELECTED_FACTORS',k,co,[(str(q),int(m))for q,m in fac if len(q)<90],flush=True)
print('COMMON_GCD_FACTORS',g.factor(),flush=True)
Pnum=remainder(PP,1);print('P_NUM_FACTORS',clear(Pnum).factor(),flush=True)
Path('work/5404_global_Sunit_Phi_quadratic_reduction.json').write_text(json.dumps({'variables':c.names(),'Q_and_Phi':list(map(str,Q)),'P':str(PP),'f2_den':str(a),'f2_num':str(rhs),'Phi_cleared_num':list(map(str,N)),'P_cleared_num':str(Pnum),'common_gcd_after_clearI_remove_f':str(g)},indent=2)+'\n')
