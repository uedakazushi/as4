from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
import sympy as s
st=time.monotonic();dat=json.load(open('work/5334_Szero_Hzero_marked_E_model.json'));ctx=fmpq_mpoly_ctx.get(tuple(dat['variables']));f,E,I,h,y=ctx.gens();unit=h*I-1;red=lambda q:divmod(q,unit)[1];B=-2*h**3+h*h*y-1;L=(y-h)*B;r=-4*h**4;zero=ctx.constant(0);outputs=[]
for br in [0,2]:
 image=[f,br*h,I,h,y];res=[]
 for q in dat['Phi']:
  p=fmpq_mpoly(q,ctx).compose(*image);ans=zero
  for m,c in p.to_dict().items():
   k=m[0]//2;assert k<=2;mm=(m[0]%2,)+m[1:];ans+=ctx.from_dict({mm:c})*r**k*L**(2-k)
  ans=red(ans);res.append(ans)
 nonzero=[]
 for q in res:
  if not q:continue
  q=q//f**min(m[0]for m in q.monoms());sh=max(m[2]for m in q.monoms());q=red(q*h**sh);assert all(m[2]==0 for m in q.monoms());nonzero.append(q)
 g=nonzero[0]
 for q in nonzero[1:]:g=g.gcd(q)
 expr=s.sympify(str(g).replace('^','**'));Is,hs=s.symbols('I h');print('BRANCH',br,'GCD',s.factor(expr.subs(Is,1/hs)),'TERMS',[len(q)for q in res],time.monotonic()-st,flush=True)
 outputs.append({'E_over_h':br,'gcd':str(g),'cleared_remainders':[str(q)for q in res]})
Path('work/5335_Hzero_two_E_Phi_conditions.json').write_text(json.dumps({'variables':ctx.names(),'branches':outputs,'denominator':str(L),'f_square_numerator':str(r),'seconds':time.monotonic()-st},indent=2)+'\n')
