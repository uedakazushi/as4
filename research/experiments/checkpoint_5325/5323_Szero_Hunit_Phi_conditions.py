from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
import sympy as s
st=time.monotonic();dat=json.load(open('work/5322_global_Szero_h_t_model.json'));ctx=fmpq_mpoly_ctx.get(tuple(dat['variables']));I,J,h,t,f=ctx.gens();units=[h*I-1,t*J-1]
def red(q):
 for u in units:q=divmod(q,u)[1]
 return q
r=h*t*t;D=4-r;res=[]
for q in dat['Phi']:
 poly=fmpq_mpoly(q,ctx);ans=ctx.constant(0)
 for m,c in poly.to_dict().items():
  k=m[-1]//2;assert k<=2
  mm=m[:-1]+(m[-1]%2,);ans+=ctx.from_dict({mm:c})*r**k*D**(2-k)
 ans=red(ans);res.append(ans)
 print('PHI_REM',len(res)-1,str(ans),flush=True)
polys=[q//f**min(m[-1]for m in q.monoms())for q in res if q];g=polys[0]
for p in polys[1:]:g=g.gcd(p)
print('LAURENT_COMMON_GCD',str(g),time.monotonic()-st,flush=True)
ss=s.sympify(str(g).replace('^','**'));Is,Js,hs,ts,fs=s.symbols('I J h t f');print('GCD_FACTOR_QQ',s.factor(ss.subs({Is:1/hs,Js:1/ts})),flush=True)
Path('work/5323_Szero_Hunit_Phi_conditions.json').write_text(json.dumps({'variables':ctx.names(),'Phi_cleared_remainders':[str(q)for q in res],'gcd':str(g),'seconds':time.monotonic()-st},indent=2)+'\n')
