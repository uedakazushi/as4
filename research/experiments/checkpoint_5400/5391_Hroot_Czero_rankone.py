from pathlib import Path
import sys,json
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
c=fmpq_mpoly_ctx.get(('f','p','I','H','y'));f,p,I,H,y=c.gens();z=c.constant(0);o=c.constant(1);r=lambda q:divmod(q,H*I-1)[1]
x=I+y*H-H*H;A=2*I;D=-I-2*H*H+H*y;w=H*y*y-2*H*H*y-1;j=r((H-y)*f/2+(H*x+1)*p*I/4)
im=[A,H,z,D,f,j,p,w,x,y];Q=[r(q.compose(*im))for q in src[:30]];PP=r(P.compose(*im))
def clear(q):
 if not q:return q
 n=max(ex[2]for ex in q.monoms());out=z
 for ex,a in q.to_dict().items():ee=list(ex);ee[3]+=n-ee[2];ee[2]=0;out+=c.from_dict({tuple(ee):a})
 return out
for k,q in enumerate(Q[:15]):print('Q',k,clear(q).factor(),flush=True)
print('P',clear(PP).factor(),flush=True)
Path('work/5391_Hroot_Czero_rankone.json').write_text(json.dumps({'variables':c.names(),'sources':list(map(str,Q)),'P':str(PP)},indent=2)+'\n')
