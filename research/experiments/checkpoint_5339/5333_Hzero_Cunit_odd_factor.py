from pathlib import Path
import sys,json,time
import sympy as s
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
st=time.monotonic();old,Q,Phi,P=fresh_Szero_sources('.');ctx=fmpq_mpoly_ctx.get(('j','k','A','D','x','y'));j,k,A,D,x,y=ctx.gens();z=ctx.constant(0);one=ctx.constant(1);T=A+2*D;w=T*y/2+A*T/4;im=[A,z,-one,D,k*j,j,T*j/2,w,x,y];qs=[q.compose(*im)for q in Q];R0=(4*y-T)*k+4-x*T
loc=dict(zip(ctx.names(),s.symbols(ctx.names())));polys=[]
for n in [0,2,4,5,6,14]:
 q=qs[n]//j if qs[n]else z
 expr=s.factor(s.sympify(str(q).replace('^','**'),locals=loc));print('ODD',n,str(expr),flush=True);polys.append([n,str(q)])
# Remainders without dividing by 4y-T: resultant of the two linear k equations.
rs=[]
rr=s.sympify(str(R0).replace('^','**'),locals=loc);kk=loc['k']
for n,q in polys:
 if n in [6,14]:
  re=s.factor(s.resultant(rr,s.sympify(q.replace('^','**'),locals=loc),kk));rs.append([n,str(re)]);print('RESULTANT_WITH_R0',n,str(re),flush=True)
Path('work/5333_Hzero_Cunit_odd_factor.json').write_text(json.dumps({'variables':ctx.names(),'odd_divided_by_j':polys,'resultants':rs,'R0':str(R0),'seconds':time.monotonic()-st},indent=2)+'\n')
