from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/5313_global_fixed_Szero_sources.json'));old=fmpq_mpoly_ctx.get(tuple(data['variables']));ctx=fmpq_mpoly_ctx.get(('d','i'));d,i=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0);unit=d*i-1
red=lambda q:divmod(q,unit)[1]
images=[zero,one,-one,d,d*d+4*i,3*i,d+2*i*i]
Q=[red(fmpq_mpoly(q,old).compose(*images))for q in data['Q']];Phi=[red(fmpq_mpoly(q,old).compose(*images))for q in data['Phi']];P=red(fmpq_mpoly(data['P'],old).compose(*images));print('Qallzero',all(not q for q in Q),'Phi',[str(q)for q in Phi],'P',str(P),time.monotonic()-st,flush=True)
x,y=images[-2:];G=red(8*x**3-x*x*y*y-70*x*y+8*y**3+343);Delta=red(x*x*y*y-4*x**3-4*y**3+18*x*y-27);print('Gamma',str(G),'Delta',str(Delta),flush=True)
Path('work/5315_fixed_Szero_Hunit_model.json').write_text(json.dumps({'variables':ctx.names(),'V':['0','0','0','-4','0','0','-1','0','d','0','0','d^2+4*i'],'x':str(x),'y':str(y),'Q':[str(q)for q in Q],'Phi':[str(q)for q in Phi],'P':str(P),'Gamma':str(G),'Delta':str(Delta),'seconds':time.monotonic()-st},indent=2)+'\n')
