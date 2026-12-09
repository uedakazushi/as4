from pathlib import Path
import json,struct,itertools,functools,math,time,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('tau',));W=wc.gens()[:9];tau=wc.gens()[9];zero=wc.constant(0);one=wc.constant(1)
def specialize(text,ctx=pc):
 p=fmpq_mpoly(text,ctx);dd={}
 for ex,c in p.to_dict().items():
  ee=(0,)*9+(int(ex[-1]),);dd[ee]=dd.get(ee,fmpq(0))+c*2**int(ex[-2])
 return wc.from_dict(dd)
desc=json.load(open('work/6428_fresh_descended_original_L.json'));L=[[specialize(s)for s in r['descended_L_coefficients']]for r in desc['reports']]
A=[list(row)for row in L]
for row in A:row[7]-=2*row[0]
pv=[7,2,10];free=[j for j in range(12)if j not in pv];M=[[row[j]for j in pv]for row in A]
def det(m):
 if len(m)==1:return m[0][0]
 return sum(((-1)**j*m[0][j]*det([row[:j]+row[j+1:]for row in m[1:]])for j in range(len(m))),zero)
D=det(M);assert D==256
inverse=[[((-1)**(i+j))*det([row[:i]+row[i+1:]for q,row in enumerate(M)if q!=j])/256 for j in range(3)]for i in range(3)]
images=[None]*12
for i,j in enumerate(free):images[j]=W[i]
for i,j in enumerate(pv):images[j]=-sum((inverse[i][h]*A[h][q]*images[q]for h in range(3)for q in free),zero)
images[0]-=2*images[7]
scale=math.lcm(*(int(c.denominator)for p in images for c in p.to_dict().values()));images=[p*scale for p in images]
assert all(not sum((c*v for c,v in zip(row,images)),zero)for row in L)
# The free-coordinate block is a nonzero constant times the identity, and the
# selected original L determinant is256: this is the FULL closed kernel.
old=json.load(open('work/5889_double_surface_conditional_model.json'));oldctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))
def oldspec(text):
 p=fmpq_mpoly(text,oldctx);dd={}
 for ex,c in p.to_dict().items():ee=tuple(map(int,ex[:9]))+(int(ex[10]),);dd[ee]=dd.get(ee,fmpq(0))+c*2**int(ex[9])
 return wc.from_dict(dd)
oldD=specialize(old['embedding_common_denominator']);assert len(oldD)==1 and oldD
assert all(oldD*a==scale*oldspec(b)for a,b in zip(images,old['restricted12top_scaled']))
source=json.load(open('work/6428_fresh_two_parameter_original_source.json'));zctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));C=[[zero]*12 for _ in range(12)]
for (i,j),text in zip(itertools.combinations(range(12),2),source['congruence_C_upper']):
 C[i][j]=fmpq_mpoly(text,zctx).compose(*(images+[wc.constant(2),tau]));C[j][i]=-C[i][j]
normalizers=[]
def primitive(p):
 if not p:normalizers.append({'zero':True});return p
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));power=min(int(e[9])for e in p.monoms());q=wc.from_dict({tuple(map(int,e[:9]))+(int(e[9])-power,):c/g for e,c in p.to_dict().items()});normalizers.append({'integer_denominator':str(den),'positive_integer_content':str(g),'tau_unit_power':power});return q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
extra=[];indices=list(itertools.combinations(range(12),8))
for i,ix in enumerate(indices):
 extra.append(primitive(pf(ix)))
 if i%100==0:print('ALL_ORIGINAL_PF_ON_FULL_K2_NINE_KERNEL',i,'seconds',time.monotonic()-st,flush=True)
P=primitive(pf(tuple(range(6))));oldP=oldspec(old['P']);assert P and oldP
def unit_normal(p):
 power=min(int(e[9])for e in p.monoms());q=wc.from_dict({tuple(map(int,e[:9]))+(int(e[9])-power,):c for e,c in p.to_dict().items()});lead=q.leading_coefficient();return q/lead,lead,power
pn,pl,pe=unit_normal(P);qn,ql,qe=unit_normal(oldP);assert pn==qn,'OLD_AND_NEW_ORIGINAL_P_DIFFER_BY_NONUNIT_FACTOR'
raw=Path('work/6431_conditional_original_k2_three_A.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(ns,nt)==(708,3);at=16;source_records=[];target_records=[]
for j in range(ns+nt):
 begin=at;key,nr=struct.unpack_from('<II',raw,at);at+=8
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,at);at+=12
  for _ in range(nn):ex,nc=struct.unpack_from('<II',raw,at);at+=8+nc
 (source_records if j<ns else target_records).append(raw[begin:at])
assert at==len(raw);out='work/6445_conditional_k2_all_original_pf_sources.bin'
with open(out,'wb')as f:
 f.write(struct.pack('<IIII',magic,0,ns+495,nt))
 for r in source_records:f.write(r)
 for j,p in enumerate(extra):
  groups={}
  for ex,c in p.to_dict().items():
   assert sum(ex[:9])==4 and c.denominator==1 and ex[9]<256;row=sum(int(e)<<(4*i)for i,e in enumerate(ex[:9]));groups.setdefault(row,{})[int(ex[9])<<8]=int(c)
  f.write(struct.pack('<II',20000+j,len(groups)))
  for row,dd in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for ex,c in sorted(dd.items()):v=str(c).encode();f.write(struct.pack('<II',ex,len(v)));f.write(v)
 for r in target_records:f.write(r)
r={'status':'EXACT_ALL495_ORIGINAL_PF_ADDED_TO_CONDITIONAL_K2_FULL_NINE_KERNEL_NOT_ADDITIONAL_NECESSITY','full_original_L3_pivot_determinant':'256','image_constant_scale':scale,'all12_original_L_kernel_images':list(map(str,images)),'old_nine_embedding_differs_only_by_recorded_unit':True,'old_embedding_unit':str(oldD),'new_original_P_to_old_P_QQ_tau_unit':{'QQscalar':str(pl/ql),'tau_power':pe-qe},'all495_Pf_subsets':indices,'all496_normalizers':normalizers,'all708_prior_sources_and3targets_byte_unchanged':True,'input_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(Path(out).read_bytes()).hexdigest(),'source_count':1203,'target_count':3,'seconds':time.monotonic()-st};Path('work/6445_full_original_pf_k2_source_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
