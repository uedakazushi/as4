from pathlib import Path
import json,gzip,itertools,struct,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();vchars=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1];fchars=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
# Fresh characteristic-zero equivariance; no finite-field zero inference.
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for k,ss in enumerate(row):
  q=fmpq_mpoly(ss,pc);assert q.compose(x,y,-t)*vchars[k]==fchars[i]*fchars[j]*q
print('EXACT_GLOBAL_T_FLIP_EQUIVARIANCE_N66X12',time.monotonic()-st,flush=True)
data=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));groups=[];keys=[]
for key,ss in enumerate(data['source']+data['targets']):
 dd={}
 for ex,c in fmpq_mpoly(ss,ctx).to_dict().items():
  if ex[14]:continue
  parity=sum(int(ex[j])for j in range(12)if vchars[j]==-1)%2
  row=sum(int(ex[j])<<(4*j)for j in range(12));mon=int(ex[12])|(int(ex[13])<<8);cs=dd.setdefault(row,{})
  cs[mon]=cs.get(mon,fmpq(0))+c
  assert parity in [0,1]
 dd={r:{m:c for m,c in cs.items()if c}for r,cs in dd.items()};dd={r:cs for r,cs in dd.items()if cs};parities={sum(((r>>(4*j))&15)for j in range(12)if vchars[j]==-1)%2 for r in dd};assert len(parities)<=1
 if key>=len(data['source']):assert parities=={1}
 if parities=={1}:groups.append(dd);keys.append(key)
ns=len(groups)-3;assert ns==826 and keys[-3:]==list(range(1665,1668));prime=998244353
for exact in [False,True]:
 path=Path('work/4141_tzero_odd_M4_'+('QQ'if exact else'GF')+'.bin')
 with path.open('wb')as out:
  out.write(struct.pack('<IIII',0x41533451 if exact else 0x4153344D,0 if exact else prime,ns,3))
  for key,dd in zip(keys,groups):
   out.write(struct.pack('<II',key,len(dd)))
   for r,cs in dd.items():
    out.write(struct.pack('<QI',r,len(cs)))
    for m,c in cs.items():
     a,b=int(c.numerator),int(c.denominator);assert abs(a)<2**63 and b<2**64
     out.write(struct.pack('<IqQ',m,a,b)if exact else struct.pack('<II',m,a*pow(b,-1,prime)%prime))
 print('EXPORTED',path,path.stat().st_size,time.monotonic()-st,flush=True)
Path('work/4141_tzero_odd_M4_metadata.json').write_text(json.dumps({'status':'EXACT_PARITY_SOURCE_EXPORT_NO_TARGET_MEMBERSHIP_PROOF','source_keys':keys[:ns],'target_keys':keys[ns:],'source_count':ns,'row_count':len({r for dd in groups for r in dd}),'involution_diagonal':vchars,'source_cache_sha256':__import__('hashlib').sha256(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()).hexdigest(),'fresh_global_equivariance_verified':True,'seconds':time.monotonic()-st},indent=2)+'\n')
