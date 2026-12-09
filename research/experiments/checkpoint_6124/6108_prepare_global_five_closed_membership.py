from pathlib import Path
import json,struct,time,math,hashlib,sys,random
from flint import fmpz_poly,nmod_mat
start=time.monotonic();src=Path('work/5894_double_surface_conditional_708_plus9.bin');data=src.read_bytes();magic,unused,ns,nt=struct.unpack_from('<IIII',data);assert(magic,ns,nt)==(0x4153344B,708,9)
pos=16;cols=[];keys=[];rows=set();M=0
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,pos);pos+=8;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
  for q in range(nn):
   e,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc;assert not e>>16
   dd[e]=c;M=max(M,(e>>8)&255)
  col[row]=dd;rows.add(row)
 keys.append(key);cols.append(col)
assert pos==len(data);rows=sorted(rows);assert len(rows)==495
print('RAW_708_PLUS9_READY','M',M,'seconds',time.monotonic()-start,flush=True)
kp1=fmpz_poly([1,1]);cache={}
def specialize(dd):
 result=fmpz_poly([])
 for e,c in dd.items():
  if e not in cache:
   a,b=e&255,(e>>8)&255;power=a+M-b;assert power>=0
   cache[e]=(kp1**(2*b)).left_shift(power)
  result=result+cache[e]*c
 return result
uni=[{r:specialize(dd)for r,dd in col.items()}for col in cols]
Breport=json.load(open('work/6106_global_five_frame_field_membership.json'))
from flint import fmpz_mpoly_ctx,fmpz_mpoly
pc=fmpz_mpoly_ctx.get(('k',))
B=[[fmpz_mpoly(c,pc)for c in row]for row in Breport['primitive_five_linear_rows']]
B=[[fmpz_poly([int(p.to_dict().get((e,),0))for e in range(max(0,int(p.degrees()[0])+1))])for p in row]for row in B]
targets=[]
for b in B:
 col={}
 for r in rows:
  value=sum((b[j]*uni[708+j].get(r,fmpz_poly([]))for j in range(9)),fmpz_poly([]))
  if value:col[r]=value
 targets.append(col)
combined=uni[:708]+targets
normalizers=[]
for j,col in enumerate(combined):
 vals=[p for p in col.values()if p];v=min(next(e for e,c in enumerate(p.coeffs())if c)for p in vals);g=math.gcd(*(abs(int(c))for p in vals for c in p.coeffs()))
 combined[j]={r:p.right_shift(v)//g for r,p in col.items()if p}
 normalizers.append({'removed_k_power':v,'integer_content':str(g)})
print('SPECIALIZED_AND_NORMALIZED','seconds',time.monotonic()-start,flush=True)
prime=1009;k=int(sys.argv[1])if len(sys.argv)>1 else 8;prefix=sys.argv[2]if len(sys.argv)>2 else 'work/6108_global_five_basis456';alternate=len(sys.argv)>3;t=(k+1)**2*pow(k,-1,prime)%prime
vectors=[[int(p(k))%prime for r in rows for p in [col.get(r,fmpz_poly([]))]]for col in combined]
order=sorted(range(708),key=lambda j:(max(p.degree()for p in combined[j].values()),sum(p.length()for p in combined[j].values()),len(combined[j]),j))
if alternate:
 rng=random.Random(6116);cost=[rng.random()for _ in range(708)];order=sorted(range(708),key=lambda j:(max(p.degree()for p in combined[j].values()),cost[j]))
RM,rank=nmod_mat([[vectors[j][i]for j in order]for i in range(495)],prime).rref();assert rank==456,rank
chosen=[order[next(j for j in range(708)if RM[i,j])]for i in range(rank)]
minor_mat,mrank=nmod_mat([vectors[j]for j in chosen],prime).rref();assert mrank==rank
minor=[rows[next(i for i in range(495)if minor_mat[j,i])]for j in range(rank)]
assert nmod_mat([vectors[j]for j in chosen]+vectors[708:],prime).rank()==rank
print('SELECTOR456_READY','seconds',time.monotonic()-start,flush=True)
checks=0
for kval in [8,27,144]:
 tau=(kval+1)**2*pow(kval,-1,prime)%prime
 for j,col in enumerate(combined):
  for r in rows:
   if j<708:
    expected=sum(c*pow(kval,e&255,prime)*pow(tau,(e>>8)&255,prime)for e,c in cols[j].get(r,{}).items())%prime
   else:
    expected=0
    for h in range(9):
     orig=sum(c*pow(kval,e&255,prime)*pow(tau,(e>>8)&255,prime)for e,c in cols[708+h].get(r,{}).items())%prime
     expected+=int(B[j-708][h](kval))*orig
    expected%=prime
   norm=normalizers[j]
   assert int(col.get(r,fmpz_poly([]))(kval))*pow(kval,norm['removed_k_power'],prime)*int(norm['integer_content'])%prime==expected*pow(kval,M,prime)%prime,(kval,j,r)
   checks+=1
out=Path(prefix+'.bin');outkeys=[keys[j]for j in chosen]+list(range(3000,3005))
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,495,5));f.write(struct.pack('<'+'I'*len(outkeys),*outkeys));f.write(struct.pack('<'+'Q'*rank,*minor))
 for j in chosen+list(range(708,713)):
  col=combined[j];f.write(struct.pack('<I',len(col)))
  for r,p in sorted(col.items()):
   dd=[(e,int(c))for e,c in enumerate(p.coeffs())if c];assert max(e for e,c in dd)<256
   f.write(struct.pack('<QI',r,len(dd)))
   for e,c in dd:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
report={'status':'EXACT_UNIVARIATE_GLOBAL_FIVE_TARGET_INPUT_BUILT_NOT_MEMBERSHIP_PROOF','original_source':str(src),'original_source_sha256':hashlib.sha256(data).hexdigest(),'common_k_clearer':M,'selection_prime':prime,'selection_k':k,'selection_tau':t,'source_count':456,'all_rows':495,'target_count':5,'target_linear_rows':Breport['primitive_five_linear_rows'],'source_indices':chosen,'source_keys':[keys[j]for j in chosen],'minor_rows':minor,'column_keys':outkeys,'selected_normalizers':[normalizers[j]for j in chosen+list(range(708,713))],'all_source_normalizers':normalizers,'independent_point_input_checks':checks,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'output_bytes':out.stat().st_size,'seconds':time.monotonic()-start,'scope':'Positive exact substitution/input controls only; finite-field456 selector is NOT generic rank upper or closed membership proof. Source normalization removes ONLY k powers and nonzero integer contents.'}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],'bytes',report['output_bytes'],'checks',checks,'seconds',report['seconds'],flush=True)
