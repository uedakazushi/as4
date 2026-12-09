from pathlib import Path
import json,gzip,itertools,struct,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));weights=[0,5,2,1,3,4,1,0,5,2,4,3];fw=[5,1,0,3,2,4,5,2,1,1,0,3];a=[0,1,1,2,0,2,2,0,1,1,2,0];b=[0,1,0,1,1,0,1,0,1,0,0,1];ac=[0,2,1,0,2,1];bc=[0,1,0,1,0,1]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for k,ss in enumerate(row):
  for ex,c in fmpq_mpoly(ss,pc).to_dict().items():assert(2*int(ex[0])+4*int(ex[1])+3*int(ex[2])+weights[k]-fw[i]-fw[j])%6==0
print('EXACT_ALL_GLOBAL_N_COEFFICIENT_MU6_WEIGHTS',time.monotonic()-st,flush=True)
data=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));groups=[];keys=[];metadata=[]
for key,ss in enumerate(data['source']+data['targets']):
 if key==1665:continue
 poly=fmpq_mpoly(ss,ctx);char=None;items=[]
 for ex,c in poly.to_dict().items():
  wt=(sum(weights[j]*int(ex[j])for j in range(12))+2*int(ex[12])+4*int(ex[13])+3*int(ex[14]))%6
  if char is None:char=wt
  assert char==wt,('NOT_MU6_HOMOGENEOUS',key)
  A=int(ex[12])-int(ex[13])+sum(a[j]*int(ex[j])for j in range(12));B=int(ex[14])+sum(b[j]*int(ex[j])for j in range(12));assert(A-ac[char])%3==0 and(B-bc[char])%2==0
  inv=(int(ex[13]),(A-ac[char])//3,(B-bc[char])//2);row=sum(int(ex[j])<<(4*j)for j in range(12));items.append((row,inv,c))
 if not items:continue
 mins=tuple(min(ex[j]for row,ex,c in items)for j in range(3));dd={}
 for row,ex,c in items:
  ee=tuple(ex[j]-mins[j]for j in range(3));assert all(0<=e<256 for e in ee);mon=ee[0]|ee[1]<<8|ee[2]<<16;cs=dd.setdefault(row,{});cs[mon]=cs.get(mon,fmpq(0))+c
 dd={r:{e:c for e,c in cs.items()if c}for r,cs in dd.items()};dd={r:cs for r,cs in dd.items()if cs};groups.append(dd);keys.append(key);metadata.append({'source_key':key,'character':char,'removed_invariant_monomial':mins,'root_scaling':[ac[char],bc[char]]})
ns=len(groups)-2;assert keys[-2:]==[1666,1667];prime=998244353
for exact in [False,True]:
 path=Path('work/4163_global_invariant_M4_'+('QQ'if exact else'GF')+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533451 if exact else 0x4153344D,0 if exact else prime,ns,2))
  for key,dd in zip(keys,groups):
   f.write(struct.pack('<II',key,len(dd)))
   for row,cs in dd.items():
    f.write(struct.pack('<QI',row,len(cs)))
    for m,c in cs.items():
     nn,den=int(c.numerator),int(c.denominator);assert abs(nn)<2**63 and den<2**64;f.write(struct.pack('<IqQ',m,nn,den)if exact else struct.pack('<II',m,nn*pow(den,-1,prime)%prime))
 print('EXPORTED_INVARIANT_M4',path,path.stat().st_size,time.monotonic()-st,flush=True)
r={'status':'EXACT_MU6_WEIGHT_AND_LAURENT_COORDINATE_EXPORT_NO_TARGET_MEMBERSHIP_PROOF','invariant_parameters':['s=x*y','q=x^3','u=t^2'],'generic_inverted_original_parameters':['x','y','t'],'V_x_powers':a,'V_t_powers':b,'compact_variable_weights_mod6':weights,'source_count':ns,'target_keys':keys[-2:],'column_scalings':metadata,'row_count':len({r for dd in groups for r in dd}),'seconds':time.monotonic()-st};Path('work/4163_global_invariant_M4_metadata.json').write_text(json.dumps(r,indent=2)+'\n')
