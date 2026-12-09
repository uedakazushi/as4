from pathlib import Path
exec(Path('work/5487_general_Sunit_source_probe.py').read_text().split("report={'status'")[0])
CC=[[zero]*12 for _ in range(12)]
for (a,b),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):CC[a][b]=sum((param(s)*v for s,v in zip(row,V)),zero);CC[b][a]=-CC[a][b]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));bc=fmpq_mpoly_ctx.get(('C','I','J','H','y','t'));C,I,J,H,y,t=bc.gens();z=bc.constant(0);o=bc.constant(1)
def red(p):return divmod(divmod(p,I*H-1)[1],J*t-1)[1]
x=I+y*H-H*H;f=-2*H*J;A=2*H*(y-2*H-C);D=-H*(2*H+C);j=-2*I*J+t*(I-H*H)/2;p=-4*J;w=H*y*y-2*H**3-4*H*H*y-1-2*H*(H+y)*C
images=[A,H,C,D,f,j,p,w,x,y,t];PP=red(P.compose(*images));QQ=[red(q.compose(*images))for q in Q]
report={'status':'PASS_FRESH_CONSTRUCTED_PT4_BOUNDARY_RESTRICTION','variables':['C','I','J','H','y','t'],'P':str(PP),'Q15':list(map(str,QQ)),'seconds':time.monotonic()-st};Path('work/5498_general_constructed_pt4_boundary_P.json').write_text(json.dumps(report,indent=2)+'\n');print('P_BOUNDARY=',str(PP),flush=True);print('P_FACTOR',[(str(q),int(m))for q,m in PP.factor()[1]],flush=True)
for k,q in enumerate(QQ):
 if q:print('Q',k,str(q),flush=True)
