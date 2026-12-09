from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5389_Hroot_Sunit_E_reduction.json'));old=fmpq_mpoly_ctx.get(tuple(s['variables']));c=fmpq_mpoly_ctx.get(('f','I','H','C','y'));f,I,H,C,y=c.gens();z=c.constant(0);r=lambda q:divmod(q,H*I-1)[1]
E=-(5*H**3+4*H*H*C-2*H*H*y+1)*I/2
im=[f,z,z,E,I,H,C,y];Q=[r(fmpq_mpoly(q,old).compose(*im))for q in s['standard_odd_30Q']];P=r(fmpq_mpoly(s['standard_odd_P'],old).compose(*im))
def clear(q):
 if not q:return q
 n=max(ex[1]for ex in q.monoms());out=z
 for ex,a in q.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=c.from_dict({tuple(ee):a})
 return out
q=clear(Q[1]);a=z;b=z
for ex,co in q.to_dict().items():assert ex[0]in[0,2];ee=(0,)+ex[1:];v=c.from_dict({ee:co});a+=v if ex[0]else z;b+=v if not ex[0]else z
rhs=-b;print('F2_DEN',a.factor(),'F2_NUM',rhs.factor(),flush=True)
def remainder(q,n):
 out=z
 for ex,co in q.to_dict().items():
  assert ex[0]//2<=n;ee=(ex[0]%2,)+ex[1:];out+=c.from_dict({ee:co})*rhs**(ex[0]//2)*a**(n-ex[0]//2)
 return r(out)
for k,q in enumerate(Q[15:]):print('PHI_NUM',k,clear(remainder(q,2)).factor(),flush=True)
print('P_NUM',clear(remainder(P,1)).factor(),flush=True)
Path('work/5395_Hroot_standard_Eunit_Phi.json').write_text(json.dumps({'variables':c.names(),'E':str(r(E)),'sources':list(map(str,Q)),'P':str(P),'F2_den':str(a),'F2_num':str(rhs),'Phi_num':[str(remainder(q,2))for q in Q[15:]],'P_num':str(remainder(P,1))},indent=2)+'\n')
