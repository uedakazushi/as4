from pathlib import Path
import struct,io,json,math,time
from flint import fmpq,fmpq_mpoly_ctx
st=time.monotonic();inp=io.BytesIO(Path('work/4506_discriminant_mu3_M4.bin').read_bytes());rd=lambda:struct.unpack('<I',inp.read(4))[0];rq=lambda:struct.unpack('<Q',inp.read(8))[0];magic,_,ns,nt=[rd()for _ in range(4)];ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));q,*w=ctx.gens();cols=[]
for j in range(ns+nt):
 key,n=rd(),rd();dd={}
 for _ in range(n):
  row,nn=rq(),rd();m=tuple((row>>(4*k))&15 for k in range(9))
  for _ in range(nn):e,ln=rd(),rd();dd[(e,)+m]=fmpq(int(inp.read(ln)))
 cols.append(ctx.from_dict(dd))
Q=[]
for j in range(15):
 v,rem=divmod(cols[45*j],w[0]**2);assert not rem;Q.append(v)
P,rem=divmod(cols[1170],w[0]-2*w[4]);assert not rem and P;pf=cols[675:1170];record={'Q':list(map(str,Q)),'P':str(P),'Pf':list(map(str,pf))};Path('work/4508_discriminant_mu3_sources.json').write_text(json.dumps(record)+'\n');print('SOURCE_COUNT',sum(bool(z)for z in pf),flush=True)
for case,value in [('affine',ctx.constant(1)),('boundary',ctx.constant(0))]:
 sub=[q]+w[:8]+[value];sources=[f.compose(*sub)for f in Q+pf];sources=[p for p in sources if p];p=P.compose(*sub);lines=['ring r=(0,qq),('+','.join('w'+str(j)for j in range(8))+',zz),dp;short=0;option(redSB);','poly PP='+str(p)+';','ideal I='+','.join(map(str,sources))+',zz*PP-1;','print("MU3_'+case.upper()+'_READY");','ideal G=std(I);','print("G_BEGIN");','for(int j=1;j<=size(G);j++){print(string(G[j]));}','print("G_END");','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','if(size(reduce(I,G))!=0){print("ERROR_SOURCE_REMAINDER");}','print("MU3_'+case.upper()+'_DONE");','quit;'];Path('work/4508_discriminant_mu3_'+case+'.sing').write_text('\n'.join(lines)+'\n')
print('DONE',time.monotonic()-st,flush=True)
