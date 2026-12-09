from pathlib import Path
import sys,json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
ctx=fmpq_mpoly_ctx.get(('f','j','p','I','B','H','y'));f,j,p,I,B,H,y=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
unit=B*I-1;red=lambda q:divmod(q,unit)[1]
x=I+B*y-B*B;C=B-H;D=-I-2*H*B+H*y;A=2*I;w=H*(2*I-2*B*y+y*y)-3
Q=[red(q.compose(A,H,C,D,f,j,p,w,x,y))for q in src[:30]];PP=red(P.compose(A,H,C,D,f,j,p,w,x,y));hc=red(H**3-y*H*H+x*H-1)
for k,q in enumerate(Q[:15]):print('Q',k,str(q.factor()),flush=True)
M=[[q.compose(o,z,z,I,B,H,y),q.compose(z,o,z,I,B,H,y),q.compose(z,z,o,I,B,H,y)]for q in [Q[0],Q[4]]]
a,b=M;v=[red(a[1]*b[2]-a[2]*b[1]),red(a[2]*b[0]-a[0]*b[2]),red(a[0]*b[1]-a[1]*b[0])]
print('KERNEL',list(map(str,v)),flush=True);print('P',str(PP.factor()),flush=True)
Path('work/5374_Sunit_alternate_marked_branch.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in Q]+[str(unit)],'P':str(PP),'Hcubic':str(hc),'kernel':list(map(str,v))},indent=2)+'\n')
