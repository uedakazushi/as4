from pathlib import Path
import sympy as s,time,json
from flint import fmpq_mpoly_ctx
st=time.monotonic();x,y,t,h=s.symbols('x y t h');K=s.QQ.frac_field(x,y,t);a=[K.from_sympy(s.sympify(ss.replace('^','**'),locals={'x':x,'y':y,'t':t}))for ss in Path('work/3966_reconstructed_sextic.txt').read_text().split(';')if ss.strip()];den=a[0].denom
for r in a:den=den.lcm(r.denom)
P=s.Poly(h**6*den.as_expr()+sum((r.numer*(den//r.denom)).as_expr()*h**j for j,r in enumerate(a)),h,x,y,t,domain=s.QQ);C=fmpq_mpoly_ctx.get(('h','x','y','t'));q=C.from_dict({ex:__import__('flint').fmpq(int(c.p),int(c.q))for ex,c in P.terms()});print('FACTOR_BEGIN',len(q),time.monotonic()-st,flush=True);f=q.factor();rep={'status':'EXACT_FACTOR_OF_PROPOSED_SEXTIC_ONLY_NO_SOURCE_IDENTITY','factorization':[(str(z),int(n))for z,n in f[1]],'seconds':time.monotonic()-st};Path('work/3967_sextic_factor.json').write_text(json.dumps(rep,indent=2)+'\n');print('FACTOR_DONE',[(z.degrees()[0],n,len(z))for z,n in f[1]],time.monotonic()-st,flush=True)
