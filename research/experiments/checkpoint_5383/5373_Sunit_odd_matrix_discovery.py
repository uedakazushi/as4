from pathlib import Path
import sys,json,time,itertools
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
ctx=fmpq_mpoly_ctx.get(('f','j','p','E','H','C','x','y'));f,j,p,E,H,C,x,y=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
A=2*H*(y-2*H-C)-2*E;D=E-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E
qs=[q.compose(A,H,C,D,f,j,p,w,x,y)for q in src[:30]];PP=P.compose(A,H,C,D,f,j,p,w,x,y)
M=[];odd=[]
for k,q in enumerate(qs[:15]):
 ds={sum(e[:3])%2 for e in q.monoms()}
 if ds=={1}:
  assert max(sum(e[:3])for e in q.monoms())==1;row=[q.compose(o,z,z,E,H,C,x,y),q.compose(z,o,z,E,H,C,x,y),q.compose(z,z,o,E,H,C,x,y)];assert q==sum((r*t for r,t in zip(row,[f,j,p])),z);odd.append(k);M.append(row)
print('ODD_Q_ROWS',odd,flush=True)
for k,row in zip(odd,M):print(k,list(map(str,row)),flush=True)
minor=[]
for ids in itertools.combinations(range(len(M)),3):
 a,b,c=[M[k]for k in ids];det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);minor.append(det)
 print('MINOR',ids,str(det.factor()),flush=True)
Path('work/5373_Sunit_odd_matrix.json').write_text(json.dumps({'variables':ctx.names(),'odd_indices':odd,'M':[[str(q)for q in row]for row in M],'minors':[str(q)for q in minor],'all30sources':[str(q)for q in qs],'P':str(PP)},indent=2)+'\n');print('DONE',time.monotonic()-st,flush=True)
