from pathlib import Path
import json,sys,time
from flint import fmpq_mpoly_ctx
import sympy as s
sys.path.insert(0,'code')
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
st=time.monotonic();old,Q,Phi,P=fresh_Szero_sources('.');ctx=fmpq_mpoly_ctx.get(('f','E','I','h','y'));f,E,I,h,y=ctx.gens();z=ctx.constant(0);one=ctx.constant(1);unit=h*I-1;red=lambda q:divmod(q,unit)[1];x=I+y*h-h*h;A=2*h-2*E;D=h+E;w=2*h*y+2*h*h-2*h*E;im=[A,z,-one,D,f,f*I*I,2*f*I,w,x,y];qs=[red(q.compose(*im))for q in Q];ph=[red(q.compose(*im))for q in Phi];pp=red(P.compose(*im))
loc=dict(zip(ctx.names(),s.symbols(ctx.names())));II=loc['I'];hh=loc['h']
for k,q in enumerate(qs):
 expr=s.factor(s.sympify(str(q).replace('^','**'),locals=loc).subs(II,1/hh));print('Q',k,str(expr),flush=True)
print('P',str(s.factor(s.sympify(str(pp).replace('^','**'),locals=loc).subs(II,1/hh))),flush=True)
Path('work/5334_Szero_Hzero_marked_E_model.json').write_text(json.dumps({'variables':ctx.names(),'Q':[str(q)for q in qs],'Phi':[str(q)for q in ph],'P':str(pp),'unit':str(unit),'images':[str(q)for q in im],'seconds':time.monotonic()-st},indent=2)+'\n')
