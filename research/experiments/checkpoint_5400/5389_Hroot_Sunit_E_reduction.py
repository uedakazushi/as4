from pathlib import Path
import json,sys,itertools
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
ctx=fmpq_mpoly_ctx.get(('f','j','p','E','I','H','C','y'));f,j,p,E,I,H,C,y=ctx.gens();z=ctx.constant(0);o=ctx.constant(1);unit=H*I-1;red=lambda q:divmod(q,unit)[1]
x=I+y*H-H*H;A=2*H*(y-2*H-C)-2*E;D=E-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E
Q=[red(q.compose(A,H,C,D,f,j,p,w,x,y))for q in src[:30]];PP=red(P.compose(A,H,C,D,f,j,p,w,x,y));ids=[0,2,4,5,6,14];M=[[q.compose(o,z,z,E,I,H,C,y),q.compose(z,o,z,E,I,H,C,y),q.compose(z,z,o,E,I,H,C,y)]for q in [Q[k]for k in ids]]
assert all(not red(row[0]+row[1]*I*I+2*I*row[2])for row in M)
def clear(q):
 if not q:return q
 n=max(ex[4]for ex in q.monoms());out=z
 for ex,c in q.to_dict().items():ee=list(ex);ee[5]+=n-ee[4];ee[4]=0;out+=ctx.from_dict({tuple(ee):c})
 return out
crosses=[]
for k,l in itertools.combinations(range(6),2):
 a,b=M[k],M[l];v=[red(a[1]*b[2]-a[2]*b[1]),red(a[2]*b[0]-a[0]*b[2]),red(a[0]*b[1]-a[1]*b[0])];assert red(v[1]-v[0]*I*I)==z and red(v[2]-2*I*v[0])==z;crosses.append(v[0]);print('CROSS',ids[k],ids[l],clear(v[0]).factor(),flush=True)
im=[f,f*I*I,2*f*I,E,I,H,C,y];QS=[red(q.compose(*im))for q in Q];PS=red(PP.compose(*im))
for k,q in enumerate(QS[:15]):print('STANDARD_ODD_Q',k,clear(q).factor(),flush=True)
Path('work/5389_Hroot_Sunit_E_reduction.json').write_text(json.dumps({'variables':ctx.names(),'odd_cross_scalars':list(map(str,crosses)),'all30Q':list(map(str,Q)),'standard_odd_30Q':list(map(str,QS)),'P':str(PP),'standard_odd_P':str(PS)},indent=2)+'\n')
