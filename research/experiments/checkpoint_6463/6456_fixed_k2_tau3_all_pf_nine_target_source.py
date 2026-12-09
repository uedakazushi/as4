from pathlib import Path
import struct,json,math,hashlib,time
st=time.monotonic()
def read(path,k,tau):
 raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;at=16;cols=[];keys=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,at);at+=8;col={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,at);at+=12;c=0
   for _ in range(nn):
    ex,l=struct.unpack_from('<II',raw,at);at+=8;v=int(raw[at:at+l]);at+=l;assert ex>>16==0
    if k==0:assert ex&255==0,'EXTRA_PF_INPUT_MUST_ALREADY_HAVE_ORIGINAL_KAPPA_FIXED2'
    c+=v*k**(ex&255)*tau**(ex>>8)
   if c:col[row]=c
  cols.append(col);keys.append(key)
 assert at==len(raw);return ns,nt,keys,cols,hashlib.sha256(raw).hexdigest()
ns,nt,keys,cols,parent=read('work/5894_double_surface_conditional_708_plus9.bin',2,3);assert(ns,nt)==(708,9)
es,et,ek,ec,extra_parent=read('work/6445_conditional_k2_all_original_pf_sources.bin',0,3);assert(es,et)==(1203,3)and all(j==20000+i for i,j in enumerate(ek[708:1203]))
newkeys=keys[:708]+ek[708:1203]+keys[708:];newcols=cols[:708]+ec[708:1203]+cols[708:];out='work/6456_fixed_k2_tau3_all_pf_nine_Pw_source.bin';normalizers=[]
with open(out,'wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,1203,9))
 for key,col in zip(newkeys,newcols):
  content=math.gcd(*(abs(v)for v in col.values()))if col else 1;normalizers.append({'key':key,'positive_integer_divisor':str(content)});f.write(struct.pack('<II',key,len(col)))
  for row,c in sorted(col.items()):v=str(c//content).encode();f.write(struct.pack('<QI',row,1));f.write(struct.pack('<II',0,len(v)));f.write(v)
r={'status':'FIXED_ORIGINAL_KAPPA2_TAU3_CONDITIONAL_FULL_NINE_SPACE_ALL_PF_1203_AND_NINE_ACTUAL_PW_TARGETS_ONLY','old_nine_source_sha256':parent,'extra495_source_sha256':extra_parent,'extra_serialized_k_unused_asserted_zero_at_input':True,'source_count':1203,'target_count':9,'target_keys':keys[708:],'all_nonzero_integer_normalizers':normalizers,'output_sha256':hashlib.sha256(Path(out).read_bytes()).hexdigest(),'scope':'Original construction L3 already necessary byformal781 atthispoint. No additional Aj assumed; targets Pw not vanishing sources. Full source binding of oldnine remains separate.','seconds':time.monotonic()-st};Path('work/6456_fixed_k2_tau3_source_report.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k!='all_nonzero_integer_normalizers'},flush=True)
