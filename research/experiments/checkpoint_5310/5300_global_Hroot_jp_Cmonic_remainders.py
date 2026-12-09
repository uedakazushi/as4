from pathlib import Path
import json,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,PP=sources_from_original('.',old)
ctx=fmpq_mpoly_ctx.get(('C','E','f','H','I','y'));C,E,f,H,I,y=ctx.gens();zero=ctx.constant(0);u=H*I-1
def red(q):return divmod(q,u)[1]
xx=I+y*H-H*H;A=2*H*(y-2*H-C)-2*E;D=E-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E;images=[A,H,C,D,f,f*I*I,2*f*I,w,xx,y];Q=[red(p.compose(*images))for p in src[:15]];P=red(PP.compose(*images));ph=[red(p.compose(*images))for p in src[15:30]]
print('Q_TERMS',[len(q)for q in Q],flush=True)
qmonic=red(Q[1]*I)/(-8);assert qmonic.monoms()[0]==(2,0,0,0,0,0)and qmonic.leading_coefficient()==1
R=[]
for i,q in enumerate(Q):
 if i==1:continue
 # The C^2 leading coefficient of Q1 is -8H in this normal form; invert only H.
 qq,rr=divmod(q,qmonic);rr=red(rr);R.append({'source':i,'remainder':str(rr),'quotient':str(qq)});print('QREM',i,str(rr),flush=True)
Path('work/5300_Hroot_jp_Q_remainders.json').write_text(json.dumps({'variables':ctx.names(),'Q':[str(q)for q in Q],'P':str(P),'Phi':[str(q)for q in ph],'remainders':R,'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_LAURENT_REDUCTION_ONLY_H_INVERTED',time.monotonic()-st,flush=True)
