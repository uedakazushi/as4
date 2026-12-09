from pathlib import Path
import struct,json,itertools,time,math,sys
import sympy as S
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5889_double_surface_conditional_model.json'));lm=json.load(open('work/5900_conditional_parameter_module.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));zero=pc.constant(0);one=pc.constant(1);D=one;den=[fmpq_mpoly(r['denominator'],pc)for r in lm['targets']];L=[[fmpq_mpoly(c,pc)for c in r['linear_coefficients']]for r in lm['targets']]
for p in den:D=D//D.gcd(p)*p
wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=wc.gens()[:6];z=wc.constant(0)
def embed(p):return wc.from_dict({(0,)*6+ex:c for ex,c in p.to_dict().items()})
ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);fc=F.context;pv=[2,4,5];free=[j for j in range(9)if j not in pv];A=[[GaussianMultivariateFraction(F,fc.from_dict(p.to_dict()),fc.constant(0),fc.constant(1),False)for p in row]for row in L]
for i,col in enumerate(pv):
 hit=next(j for j in range(i,3)if A[j][col]);A[i],A[hit]=A[hit],A[i];dd=A[i][col];A[i]=[p/dd for p in A[i]]
 for j in range(3):
  if j!=i and A[j][col]:cc=A[j][col];A[j]=[p-cc*q for p,q in zip(A[j],A[i])]
D=pc.constant(1)
for row in A:
 for p in row:
  assert not p.imag and len(p.den)==1 and all(ex[1]==0 for ex in p.den.monoms());dd=pc.from_dict(p.den.to_dict());D=D//D.gcd(dd)*dd
images=[None]*9
for j,col in enumerate(free):images[col]=embed(D)*V[j]
for i,col in enumerate(pv):images[col]=-sum((embed(pc.from_dict(A[i][j].real.to_dict())*(D//pc.from_dict(A[i][j].den.to_dict())))*V[free.index(j)]for j in free),z)
cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pols=[fmpq_mpoly(p,cx)for p in d['quadrics']];data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16

def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
for j in range(717):
 key=ui();dd={}
 for i in range(ui()):
  row=uq()
  for n in range(ui()):
   ex=ui();length=ui();co=int(data[pos:pos+length]);pos+=length
   if 675<=j<708:dd[tuple((row>>(4*i))&15 for i in range(9))+(ex&255,(ex>>8)&255)]=fmpq(co)
 if 675<=j<708:pols.append(cx.from_dict(dd))
assert pos==len(data)and len(pols)==48;pols.append(fmpq_mpoly(d['P'],cx));restricted=[];contents=[]
def primitive(p):
 if not p:return p
 ds=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=ds;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
for p in pols:
 p=p.compose(*(images+list(wc.gens()[6:])));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:6],{})[ex[6:]]=c
 g=zero
 for dd in groups.values():
  g=g.gcd(pc.from_dict(dd))
  if g==one:break
 contents.append(str(g))
 if g:p//=wc.from_dict({(0,)*6+ex:c for ex,c in g.to_dict().items()})
 restricted.append(primitive(p))
out={'status':'EXACT_CONDITIONAL_ON_PILOT_THREE_ADDITIONAL_LINEARS_SIX_FREE_MODEL_NOT_NECESSITY_PROOF','pivot_indices':pv,'free_indices':free,'common_D':str(D),'images':list(map(str,images)),'quadrics':list(map(str,restricted[:15])),'Phi33':list(map(str,restricted[15:48])),'P':str(restricted[48]),'removed_parameter_contents':contents,'seconds':time.monotonic()-st};Path('work/5906_conditional_six_free_model.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],'Qterms',[len(p)for p in restricted[:15]],'Phiterms',[len(p)for p in restricted[15:48]],flush=True)
for kval,tval in[(8,9),(27,9),(2,7),(-1,9)]:
 small=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6)));W=small.gens();ss=list(W)+[small.constant(kval),small.constant(tval)];qq=[p.compose(*ss)for p in restricted[:15]];pp=[p.compose(*ss)for p in restricted[15:48]];prime=1009;mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),4)});wh={e:i for i,e in enumerate(mons)}
 def vec(p):
  v=[0]*126
  for ex,c in p.to_dict().items():v[wh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 src=[q*W[i]*W[j]for q in qq for i in range(6)for j in range(i,6)]+pp;rank=nmod_mat([vec(p)for p in src],prime).rank();bctx=fmpq_mpoly_ctx.get(tuple('b'+str(i)for i in range(5)));BW=bctx.gens();bz=bctx.constant(0);bq=[q.compose(*(list(BW)+[bz]))for q in qq];bp=[q.compose(*(list(BW)+[bz]))for q in pp];bs=[q*BW[i]*BW[j]for q in bq for i in range(5)for j in range(i,5)]+bp;bm=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)});bh={e:i for i,e in enumerate(bm)}
 def bv(p):
  v=[0]*70
  for ex,c in p.to_dict().items():v[bh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 br=nmod_mat([bv(p)for p in bs],prime).rank();print('SIX_FREE_M4_BOUNDARY_GF_PROFILE',kval,tval,'rank',rank,'HF4',126-rank,'boundary',br,'bdHF4',70-br,flush=True)
